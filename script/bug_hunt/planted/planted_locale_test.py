"""The planted bug of pytests.sh's comma run: passes in the C locale and has
to fail with BH_COMMA=1 BH_TESTS=.../planted/planted_locale_test.py."""
import ctypes


def test_c_formatted_number():
    buf = ctypes.create_string_buffer(64)
    ctypes.CDLL(None).snprintf(buf, ctypes.c_size_t(64), b"%g", ctypes.c_double(1.5))
    assert buf.value == b"1.5"
