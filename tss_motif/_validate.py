"""ADDED (1.10.4): small argument checks for the Python API boundary.

The C core reads what it is given, and NumPy converts quietly, so a wrong argument type used to change a
result instead of raising: "False" is a true string, True is the integer 1, 2.5 becomes 2, and an unknown
option string silently selected the other branch. These helpers raise instead. They are called once per
public call, never inside a loop, and they do not convert values that are already correct.
"""
import math
import os

import numpy as np

__all__ = ["as_bool", "as_index", "as_int", "as_number", "as_path", "one_of", "check_counts"]


def as_bool(value, name):
    """A real boolean. Strings (including "False"), numbers and None are refused."""
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    raise TypeError("%s must be True or False, got %r" % (name, value))


def as_int(value, name, minimum=None, maximum=None, allow=()):
    """A whole number, as Python or NumPy int. Booleans and fractional floats are refused; the values in
    `allow` (such as None or "auto") pass through unchanged."""
    for a in allow:
        if value is a or (isinstance(a, str) and isinstance(value, str) and value == a):
            return value
    if isinstance(value, (bool, np.bool_)):
        raise TypeError("%s must be a whole number, not a boolean" % name)
    if isinstance(value, (int, np.integer)):
        out = int(value)
    elif isinstance(value, (float, np.floating)):
        if not math.isfinite(float(value)) or float(value) != int(value):
            raise TypeError("%s must be a whole number, got %r" % (name, value))
        out = int(value)
    else:
        raise TypeError("%s must be a whole number, got %r" % (name, value))
    if minimum is not None and out < minimum:
        raise ValueError("%s must be at least %d, got %d" % (name, minimum, out))
    if maximum is not None and out > maximum:
        raise ValueError("%s must be at most %d, got %d" % (name, maximum, out))
    return out


def as_number(value, name, minimum=None, maximum=None, allow=(), finite=True):
    """A finite number. Booleans are refused; NaN and infinity are refused unless finite=False."""
    for a in allow:
        if value is a or (isinstance(a, str) and isinstance(value, str) and value == a):
            return value
    if isinstance(value, (bool, np.bool_)):
        raise TypeError("%s must be a number, not a boolean" % name)
    if not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError("%s must be a number, got %r" % (name, value))
    out = float(value)
    if finite and not math.isfinite(out):
        raise ValueError("%s must be finite, got %r" % (name, value))
    if minimum is not None and out < minimum:
        raise ValueError("%s must be at least %g, got %g" % (name, minimum, out))
    if maximum is not None and out > maximum:
        raise ValueError("%s must be at most %g, got %g" % (name, maximum, out))
    return out


def as_index(value, name, length):
    """An index into a sequence of `length` entries. Booleans are refused, so True cannot stand for 1, and
    negative values are refused, so -1 cannot reach the C side as an unfilled buffer."""
    if isinstance(value, (bool, np.bool_)):
        raise TypeError("%s must be an integer index, not a boolean" % name)
    if not isinstance(value, (int, np.integer)):
        raise TypeError("%s must be an integer index, got %r" % (name, value))
    i = int(value)
    if not 0 <= i < length:
        raise IndexError("%s %d outside 0..%d" % (name, i, length - 1))
    return i


def as_path(value, name):
    """A file name as str or os.PathLike, returned as str, so that both behave the same everywhere."""
    if isinstance(value, (str, os.PathLike)):
        return os.fspath(value)
    raise TypeError("%s must be a file name, got %r" % (name, value))


def one_of(value, name, options):
    """An enumerated option. An unknown value raises rather than selecting the other branch."""
    if value in options:
        return value
    raise ValueError("%s must be one of %s, got %r" % (name, ", ".join(repr(o) for o in options), value))


def check_counts(a, name, width_max=None, allow_negative=False):
    """A 4 x L count or frequency matrix (rows A C G T): two dimensions, four rows, finite, and not
    negative unless allow_negative (background-corrected counts may be negative by design)."""
    arr = np.asarray(a, float)
    if arr.ndim != 2 or arr.shape[0] != 4:
        raise ValueError("%s: expected 4 x L (rows A C G T), got shape %s" % (name, (arr.shape,)))
    if arr.shape[1] < 1:
        raise ValueError("%s: width 0" % name)
    if width_max is not None and arr.shape[1] > width_max:
        raise ValueError("%s: width %d outside 1-%d" % (name, arr.shape[1], width_max))
    if not np.isfinite(arr).all():
        raise ValueError("%s: non-finite values" % name)
    if not allow_negative and arr.min() < 0:
        raise ValueError("%s: negative values" % name)
    return arr
