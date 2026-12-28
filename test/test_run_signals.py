"""A stop signal is an error, so that the finally of a run removes its temporary
files.  While a run is waiting for work its cleanup depends on, such as the worker
processes finishing the tasks they are running, the signal is taken and raised when
that work is done: stopping in the middle left the workers writing into the directory
the finally then removed."""
import os
import signal

import pytest
from flair import FlairStopped
from flair.run_signals import install_stop_handlers, stop_held


@pytest.fixture(autouse=True)
def _stop_handlers():
    "the handlers a run installs, restored for the tests that follow"
    previous = [(signum, signal.getsignal(signum)) for signum in (signal.SIGTERM, signal.SIGINT)]
    install_stop_handlers()
    yield
    for signum, handler in previous:
        signal.signal(signum, handler)


def test_a_stop_signal_is_raised_as_an_error():
    with pytest.raises(FlairStopped, match='stopped by SIGTERM'):
        os.kill(os.getpid(), signal.SIGTERM)


def test_a_stop_while_held_is_raised_when_the_work_is_done():
    done = []
    with pytest.raises(FlairStopped, match='stopped by SIGINT'):
        with stop_held('waiting'):
            os.kill(os.getpid(), signal.SIGINT)
            # the work the stop would have interrupted
            done.append('finished')
    assert done == ['finished']


def test_a_second_stop_while_held_does_not_raise_either():
    with pytest.raises(FlairStopped, match='stopped by SIGTERM'):
        with stop_held('waiting'):
            os.kill(os.getpid(), signal.SIGTERM)
            os.kill(os.getpid(), signal.SIGINT)


def test_the_handlers_are_restored_after_holding():
    with stop_held('waiting'):
        pass
    with pytest.raises(FlairStopped, match='stopped by SIGINT'):
        os.kill(os.getpid(), signal.SIGINT)


def test_an_error_in_the_held_work_is_the_one_raised():
    with pytest.raises(ValueError):
        with stop_held('waiting'):
            os.kill(os.getpid(), signal.SIGTERM)
            raise ValueError('the work failed')
    # and the handlers are back, the stop having been dropped with the failure
    with pytest.raises(FlairStopped):
        os.kill(os.getpid(), signal.SIGTERM)
