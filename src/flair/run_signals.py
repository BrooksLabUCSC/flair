"""Stopping a run on a signal.

A run removes its temporary directory in a finally, which an error reaches and a
signal does not: a run stopped by a job scheduler, or at the terminal, kept the
reads and alignments of every partition, under a name that states only which
output they belong to.

SIGTERM and SIGINT are raised as an error instead, so that the same finally runs.
SIGKILL cannot be taken, and a scheduler sends SIGTERM before it.
"""

import logging
import signal
from contextlib import contextmanager
from flair import FlairStopped

STOP_SIGNALS = (signal.SIGTERM, signal.SIGINT)


def _stop_run(signum, frame):
    raise FlairStopped(f'stopped by {signal.Signals(signum).name}')


def install_stop_handlers():
    "called by each program once its command line is parsed"
    for signum in STOP_SIGNALS:
        signal.signal(signum, _stop_run)


@contextmanager
def stop_held(doing):
    """Take a stop signal without raising it until the work in the context is done,
    then raise it, so that work the run's cleanup depends on is not left half done.
    Stopping while waiting for the worker processes left them writing into the
    temporary directory that the caller's finally then removed.  doing states what is
    waited for, since the run does not stop at once."""
    taken = []

    def take_stop(signum, frame):
        if len(taken) == 0:
            logging.info(f'stopping: {doing}')
        taken.append(signum)

    previous = [(signum, signal.signal(signum, take_stop)) for signum in STOP_SIGNALS]
    try:
        yield
    finally:
        for signum, handler in previous:
            signal.signal(signum, handler)
    if len(taken) > 0:
        raise FlairStopped(f'stopped by {signal.Signals(taken[0]).name}')
