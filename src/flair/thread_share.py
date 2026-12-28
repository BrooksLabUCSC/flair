"""Share a strict thread budget between parallel tasks and the programs they run.

Tasks such as transcriptome partitions or quantify genes run in a
multiprocessing pool with one worker per thread, and each running task counts
as one thread.  A program a task runs, such as minimap2, gets one thread plus
any it can borrow from threads left idle, which happens once the pool starts to
drain.  A task may borrow up to a share of the budget proportional to its
weight, such as its number of reads, relative to the heaviest task, so large
tasks get more of the idle threads.  Borrowed threads are returned when the
program finishes, so busy workers plus borrowed threads never exceed the
budget.

Busy workers are counted from the tasks not yet finished, not from the tasks
started: while there are at least as many unfinished tasks as threads, every
worker is busy or about to be, even one that has not reached its task yet, so
nothing is lent at the start of the pool.

init() must be called in the parent before the pool is forked, so the workers
share the counters.
"""
from contextlib import contextmanager
from flair.process_pool import fork_context

_threads = 1
_max_weight = 1
# the lock of this Array does not recover from a killed worker: one killed while
# holding it leaves the lock held, and every other worker then blocks on it.
# Accepted, since the pool reports a killed worker rather than waiting on it, so
# such a run fails instead of hanging.  Recovering means another mechanism, a
# lock that can be broken or a counter owned by the parent, not a change inside
# program_threads.
_state = None       # shared [unfinished tasks, borrowed threads]
_task_weight = 1    # weight of the task running in this process


def init(threads, tasks, max_weight=1):
    "set the thread budget, the number of tasks and the weight of the heaviest task for the next pool"
    global _threads, _max_weight, _state
    _threads = max(1, threads)
    _max_weight = max(1, max_weight)
    # the context of the pool, so the counters are the ones its workers inherit
    _state = fork_context().Array('i', [tasks, 0])


def task_start(weight=1):
    "record the weight of the task starting in this process"
    global _task_weight
    _task_weight = weight


# the two counters of the shared Array: tasks running, and threads borrowed from idle ones
RUNNING_TASKS = 0
BORROWED_THREADS = 1


def task_done():
    "record that the task running in this process has finished"
    if _state is not None:
        with _state.get_lock():
            _state[RUNNING_TASKS] -= 1


def _borrow_idle_threads(want):
    "take up to want - 1 threads from the idle part of the budget, returning how many"
    idle = _threads - min(_threads, _state[RUNNING_TASKS]) - _state[BORROWED_THREADS]
    extra = max(0, min(want - 1, idle))
    _state[BORROWED_THREADS] += extra
    return extra


def _return_threads(extra):
    "give back the threads borrowed by _borrow_idle_threads"
    _state[BORROWED_THREADS] -= extra


@contextmanager
def program_threads():
    """Context manager giving the number of threads a program run by the current
    task may use: one, plus threads borrowed from the idle part of the budget, up
    to the task's weighted share.  The borrowed threads are returned on exit."""
    extra = 0
    if _state is not None:
        want = max(1, round(_threads * _task_weight / _max_weight))
        with _state.get_lock():
            extra = _borrow_idle_threads(want)
    try:
        yield 1 + extra
    finally:
        if extra:
            with _state.get_lock():
                _return_threads(extra)
