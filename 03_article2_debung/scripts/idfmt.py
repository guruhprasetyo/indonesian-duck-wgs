"""Indonesian number format for figures: decimal comma on all axis/colorbar ticks.
Import before plotting; use dc() for numbers written into labels or annotations."""
import matplotlib.ticker as mt

_orig = mt.ScalarFormatter.__call__


def _call(self, x, pos=None):
    return _orig(self, x, pos).replace('.', ',')


mt.ScalarFormatter.__call__ = _call
_orig_off = mt.ScalarFormatter.get_offset
mt.ScalarFormatter.get_offset = lambda self: _orig_off(self).replace('.', ',')


def dc(s):
    """Decimal point -> decimal comma in a formatted number string."""
    return str(s).replace('.', ',')
