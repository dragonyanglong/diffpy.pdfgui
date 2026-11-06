"""Small adapters for magnetic PDF calculations with diffpy.mpdf."""

import os
import re

import numpy


def calculate_mpdf(
    mcif,
    rmin,
    rmax,
    rstep,
    normalized=False,
    qmin=0.0,
    qmax=0.0,
    qdamp=0.0,
    magnetic_ions=None,
    magnetic_atoms=None,
):
    """Calculate a magnetic PDF from an MCIF file.

    ``magnetic_ions`` maps 1-based phase atom indices to diffpy.mpdf
    form-factor keys, such as ``{1: "Mn2+"}``. The unnormalized ``D(r)``
    is selected by default, matching the quantity commonly measured in
    neutron experiments.
    """
    if not mcif or not os.path.isfile(mcif):
        raise ValueError("A readable magnetic CIF (MCIF) file is required")

    try:
        from diffpy.mpdf import MPDFcalculator, create_from_mcif
        from diffpy.mpdf.magutils import getFFparams
    except ImportError as error:
        raise ImportError("Magnetic PDF calculation requires diffpy.mpdf") from error

    magstructure = create_from_mcif(mcif, rmaxAtoms=rmax)
    magnetic_ions = magnetic_ions or {}
    selected = set(magnetic_atoms or ())
    if magnetic_atoms is not None and not selected:
        raise ValueError("Select at least one magnetic atom in the phase configuration")
    for species_name, species in list(magstructure.species.items()):
        atom_indices = [index + 1 for index in species.strucIdxs if index + 1 in selected]
        if magnetic_atoms is not None and not atom_indices:
            del magstructure.species[species_name]
            continue
        atom_index = atom_indices[0] if atom_indices else None
        ion = magnetic_ions.get(atom_index) if atom_index is not None else None
        if ion is None:
            raise ValueError(
                "Magnetic ion is required for atom %s (for example Mn2+); "
                "magnetic form factors depend on the ion charge" % (species.strucIdxs[0] + 1)
            )
        ion = str(ion).strip()
        ion = re.sub(r"^(\D+)(\d+)\+$", r"\1\2", ion)
        ion = re.sub(r"^(\D+)\+(\d+)$", r"\1\2", ion)
        if getFFparams(ion) == ["none"]:
            raise ValueError("No magnetic form factor is available for %s" % ion)
        species.ffparamkey = ion
    if not magstructure.species:
        raise ValueError("The MCIF file does not contain magnetic atoms")
    magstructure.makeAll()
    if not numpy.isfinite(magstructure.spins).all() or not numpy.any(magstructure.spins):
        raise ValueError("The MCIF magnetic moments are missing, non-finite, or zero")

    calculator = MPDFcalculator(
        magstruc=magstructure,
        rmin=rmin,
        rmax=rmax,
        rstep=rstep,
        qdamp=qdamp,
        qmin=qmin if qmax > 0 else -1.0,
        qmax=qmax if qmax > 0 else -1.0,
    )
    r, f_normalized, d_unnormalized = calculator.calc(both=True)
    result = f_normalized if normalized else d_unnormalized
    return numpy.asarray(r), numpy.asarray(result)
