"""The messages of the C++ code (Logger) go to Python's logging, to the logger
"refractor.framework". With logging's own defaults the warnings and errors are
then shown, on stderr, and the rest isn't; to see the progress messages:

    logging.basicConfig(level=logging.INFO)

rf.FpLogger.turn_on_logger() sends them to stdout instead, as a C++ program
does, and rf.PythonFpLogger.turn_on_logger(logger) to another logger."""
import atexit
import logging

from refractor.framework_swig.fp_logger import PythonFpLogger

PythonFpLogger.turn_on_logger(logging.getLogger("refractor.framework"))

# The C++ side holds the logger object and would let go of it after Python has
# shut down, which can crash
atexit.register(PythonFpLogger.turn_off_logger)

__all__ = []
