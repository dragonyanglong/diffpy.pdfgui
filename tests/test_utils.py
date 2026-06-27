"""Unit tests for shared PDFgui utilities."""

import pytest

from diffpy.pdfgui.utils import atomic_mass


def test_atomic_mass_accepts_element_symbol_case_variants():
    assert atomic_mass("Ni") == pytest.approx(58.6934)
    assert atomic_mass("NI") == pytest.approx(58.6934)
    assert atomic_mass("ni") == pytest.approx(58.6934)

