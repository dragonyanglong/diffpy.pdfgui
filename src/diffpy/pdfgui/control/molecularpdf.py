#!/usr/bin/env python
##############################################################################
#
# PDFgui            by DANSE Diffraction group
#                   Simon J. L. Billinge
#                   (c) 2006 trustees of the Michigan State University.
#                   All rights reserved.
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE.txt for license information.
#
##############################################################################
"""Helpers for molecular PDF calculations and refinements."""

import copy

import numpy


def setAtomIsotropicU(atom, uiso):
    """Set one atom to isotropic ADP."""
    atom.U[0, 0] = uiso
    atom.U[1, 1] = uiso
    atom.U[2, 2] = uiso
    atom.U[0, 1] = atom.U[1, 0] = 0.0
    atom.U[0, 2] = atom.U[2, 0] = 0.0
    atom.U[1, 2] = atom.U[2, 1] = 0.0
    return


def structureWithIsotropicU(struc, uiso):
    """Return a structure copy with all atoms set to isotropic ADP."""
    rv = struc.copy()
    for atom in rv:
        setAtomIsotropicU(atom, uiso)
    return rv


def structureWithSelectedIsotropicU(struc, uiso, indices):
    """Return a structure copy with selected atoms set to isotropic ADP."""
    selected = set(indices)
    rv = struc.copy()
    for idx, atom in enumerate(rv):
        if idx in selected:
            setAtomIsotropicU(atom, uiso)
    return rv


def moleculeStructure(struc, uiso):
    """Return selected molecule atoms as an unwrapped isolated structure."""
    rv = structureWithIsotropicU(struc, uiso)
    indices = struc.getMoleculeAtomIndices()
    selected_atoms = [copy.deepcopy(atom) for idx, atom in enumerate(rv) if idx in set(indices)]
    _unwrapSelectedAtoms(selected_atoms)
    rv[:] = selected_atoms
    return rv, indices


def _unwrapSelectedAtoms(atoms):
    """Move selected fractional coordinates to the nearest image cluster."""
    if not atoms:
        return
    reference = numpy.array(atoms[0].xyz, dtype=float)
    for atom in atoms[1:]:
        xyz = numpy.array(atom.xyz, dtype=float)
        atom.xyz = reference + (xyz - reference) - numpy.round(xyz - reference)
    return
