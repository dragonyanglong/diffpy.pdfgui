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
import re

import numpy


DEFAULT_BOND_TOLERANCE = 0.45
DEFAULT_COVALENT_RADIUS = 0.77


# Average covalent radii in Angstrom. Shannon radii are ionic/crystal radii
# and are not appropriate for covalent bond graph detection in organic crystals.
_COVALENT_RADII = {
    "H": 0.31,
    "B": 0.84,
    "C": 0.76,
    "N": 0.71,
    "O": 0.66,
    "F": 0.57,
    "Si": 1.11,
    "P": 1.07,
    "S": 1.05,
    "Cl": 1.02,
    "Br": 1.20,
    "I": 1.39,
}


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
    rv, molecule_indices = extractMoleculeFromSelection(rv, indices)
    return rv, molecule_indices


def findMoleculeComponents(struc, tolerance=DEFAULT_BOND_TOLERANCE):
    """Return molecule-like connected atom components in a periodic structure.

    Bonds are inferred from covalent radii plus ``tolerance`` using
    minimum-image distances. Returned atom indices are zero based.
    """
    graph = _molecularBondGraph(struc, tolerance)
    components = []
    seen = set()
    for idx in range(len(struc)):
        if idx in seen:
            continue
        component = _connectedComponent(graph, idx)
        seen.update(component)
        components.append(sorted(component))
    components.sort(key=lambda c: c[0])
    return components


def extractMolecule(struc, seed_index=0, tolerance=DEFAULT_BOND_TOLERANCE):
    """Extract one bonded molecule from a periodic structure.

    ``seed_index`` is zero based. The return value is ``(molecule, indices)``,
    where ``molecule`` is a structure copy containing only the detected
    molecule atoms and ``indices`` are the original zero-based atom indices.
    """
    if seed_index < 0 or seed_index >= len(struc):
        raise ValueError("seed_index %i is outside the structure" % seed_index)
    graph = _molecularBondGraph(struc, tolerance)
    component = sorted(_connectedComponent(graph, seed_index))
    molecule = struc.copy()
    molecule[:] = _unwrappedComponentAtoms(struc, component, graph, seed_index)
    return molecule, component


def extractMoleculeFromSelection(struc, indices, tolerance=DEFAULT_BOND_TOLERANCE):
    """Extract one bonded molecule from selected atom indices.

    If ``indices`` contains multiple disconnected molecules, the component
    that contains the first selected atom is returned.
    """
    indices = sorted(set(indices))
    if not indices:
        raise ValueError("molecule atom selection must include at least one atom")
    molecule_indices = _asymmetricUnitMoleculeIndices(struc, indices)
    if molecule_indices:
        graph = _molecularBondGraph(struc, tolerance)
        seed_index = molecule_indices[0]
        molecule = struc.copy()
        molecule[:] = _unwrappedComponentAtoms(struc, molecule_indices, graph, seed_index)
        return molecule, molecule_indices
    graph = _molecularBondGraph(struc, tolerance)
    selected = set(indices)
    seed_index = indices[0]
    component = sorted(_connectedComponentInSelection(graph, seed_index, selected))
    molecule = struc.copy()
    molecule[:] = _unwrappedComponentAtoms(struc, component, graph, seed_index)
    return molecule, component


def _asymmetricUnitMoleculeIndices(struc, indices):
    """Return original ASU atom indices when labels preserve symmetry suffixes."""
    selected = set(indices)
    labels = [getattr(atom, "label", "") for atom in struc]
    has_symmetry_copies = any(_hasSymmetryCopySuffix(label) for label in labels)
    if not has_symmetry_copies:
        return []
    molecule_indices = [idx for idx, label in enumerate(labels) if label and not _hasSymmetryCopySuffix(label)]
    if not molecule_indices:
        return []
    if not set(molecule_indices).issubset(selected):
        return []
    return molecule_indices


def _hasSymmetryCopySuffix(label):
    """Return True for labels generated from symmetry copies, e.g. C1_2."""
    return re.search(r"_\d+$", label or "") is not None


def _unwrapSelectedAtoms(atoms):
    """Move selected fractional coordinates to the nearest image cluster."""
    if not atoms:
        return
    reference = numpy.array(atoms[0].xyz, dtype=float)
    for atom in atoms[1:]:
        xyz = numpy.array(atom.xyz, dtype=float)
        atom.xyz = reference + (xyz - reference) - numpy.round(xyz - reference)
    return


def _molecularBondGraph(struc, tolerance):
    """Return adjacency sets for covalent bonds in a periodic structure."""
    tolerance = float(tolerance)
    radii = [_covalentRadius(atom.element) for atom in struc]
    xyz = [numpy.array(atom.xyz, dtype=float) for atom in struc]
    graph = [set() for _ in range(len(struc))]
    for i in range(len(struc)):
        for j in range(i + 1, len(struc)):
            cutoff = radii[i] + radii[j] + tolerance
            delta = xyz[j] - xyz[i]
            delta = delta - numpy.round(delta)
            distance = numpy.linalg.norm(struc.lattice.cartesian(delta))
            if 0.0 < distance <= cutoff:
                graph[i].add(j)
                graph[j].add(i)
    return graph


def _connectedComponent(graph, seed_index):
    """Return atom indices connected to ``seed_index``."""
    component = set()
    stack = [seed_index]
    while stack:
        idx = stack.pop()
        if idx in component:
            continue
        component.add(idx)
        stack.extend(sorted(graph[idx] - component, reverse=True))
    return component


def _connectedComponentInSelection(graph, seed_index, selected):
    """Return selected atom indices connected to ``seed_index``."""
    component = set()
    stack = [seed_index]
    while stack:
        idx = stack.pop()
        if idx in component:
            continue
        component.add(idx)
        stack.extend(sorted((graph[idx] & selected) - component, reverse=True))
    return component


def _unwrappedComponentAtoms(struc, component, graph, seed_index):
    """Return deep-copied component atoms with continuous coordinates."""
    component = set(component)
    fractional = [numpy.array(atom.xyz, dtype=float) for atom in struc]
    unwrapped = {seed_index: fractional[seed_index]}
    stack = [seed_index]
    while stack:
        idx = stack.pop()
        for neighbor in sorted(graph[idx] & component):
            if neighbor in unwrapped:
                continue
            delta = fractional[neighbor] - fractional[idx]
            delta = delta - numpy.round(delta)
            unwrapped[neighbor] = unwrapped[idx] + delta
            stack.append(neighbor)
    atoms = []
    for idx in sorted(component):
        atom = copy.deepcopy(struc[idx])
        atom.xyz = unwrapped[idx]
        atoms.append(atom)
    return atoms


def _covalentRadius(element):
    """Return a covalent radius in Angstrom for an element symbol."""
    element = element.strip()
    element = element[0].upper() + element[1:].lower()
    return _COVALENT_RADII.get(element, DEFAULT_COVALENT_RADIUS)
