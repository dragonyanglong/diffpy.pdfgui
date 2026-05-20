#!/usr/bin/env python
##############################################################################
#
# PDFgui            by DANSE Diffraction group
#                   Simon J. L. Billinge
#                   (c) 2007 trustees of the Michigan State University.
#                   All rights reserved.
#
# File coded by:    Pavol Juhas
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE.txt for license information.
#
##############################################################################
"""Small shared routines:
    numericStringSort   -- sort list of strings according to numeric value
    safeCPickleDumps    -- same as pickle.dumps, but safe for NaN and Inf
"""


def numericStringSort(lst):
    """Sort list of strings inplace according to general numeric value.
    Each string gets split to string and integer segments to create keys
    for comparison.  Signs, decimal points and exponents are ignored.

    lst  -- sorted list of strings

    No return value to highlight inplace sorting.
    """
    import re

    rx = re.compile(r"(\d+)")
    keys = [rx.split(s) for s in lst]
    for k in keys:
        k[1::2] = [int(i) for i in k[1::2]]
    newlst = sorted(zip(keys, lst))
    lst[:] = [kv[1] for kv in newlst]
    return


def safeCPickleDumps(obj):
    """Get pickle representation of an object possibly containing NaN or
    Inf. By default it uses pickle.HIGHEST_PROTOCOL, but falls back to
    ASCII protocol 0 if there is SystemError frexp() exception.

    obj -- object to be pickled

    Return pickle string.
    """

    import pickle

    ascii_protocol = 0
    try:
        s = pickle.dumps(obj, pickle.HIGHEST_PROTOCOL)
    except SystemError:
        s = pickle.dumps(obj, ascii_protocol)
    return s


def asunicode(s):
    """Convert string or bytes object to a text type."""
    rv = s
    if not isinstance(s, str):
        rv = s.decode("utf-8")
    return rv


_ELEMENT_SYMBOLS = {
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
    "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds",
    "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
}


def is_element(symbol):
    """Return True when symbol is a valid chemical element symbol."""
    symbol = symbol.strip()
    if not symbol:
        return False
    return symbol[0].upper() + symbol[1:].lower() in _ELEMENT_SYMBOLS


# End of file
