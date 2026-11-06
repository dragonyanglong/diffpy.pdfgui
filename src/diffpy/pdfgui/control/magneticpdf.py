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
    magnetic_ions=None,
    magnetic_atoms=None,
):
    """Calculate a magnetic PDF from an MCIF file.

    ``magnetic_ions`` maps MCIF atom labels or 1-based site indices to
    diffpy.mpdf form-factor keys, such as ``{"Mn1": "Mn2+"}``. The
    unnormalized ``D(r)`` is selected by default, matching the quantity
    commonly measured in neutron experiments.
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
    for index, (species_name, species) in enumerate(list(magstructure.species.items()), 1):
        if selected and index not in selected:
            del magstructure.species[species_name]
            continue
        ion = magnetic_ions.get(species_name)
        if ion is None:
            ion = magnetic_ions.get(species_name.split(".", 1)[0])
        if ion is None:
            ion = magnetic_ions.get(index, magnetic_ions.get(str(index)))
        if ion is None:
            raise ValueError(
                "Magnetic ion is required for %s (for example Mn2); "
                "magnetic form factors depend on the ion charge" % species_name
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
        qmin=qmin if qmax > 0 else -1.0,
        qmax=qmax if qmax > 0 else -1.0,
        gaussPeakWidth=0.1,
    )
    r, f_normalized, d_unnormalized = calculator.calc(both=True)
    result = f_normalized if normalized else d_unnormalized
    return numpy.asarray(r), numpy.asarray(result)
