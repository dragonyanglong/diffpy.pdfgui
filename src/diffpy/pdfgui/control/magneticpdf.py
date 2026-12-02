"""Small adapters for magnetic PDF calculations with diffpy.mpdf."""

import math
import os
import re
from fractions import Fraction

import numpy

from diffpy.structure import Structure
from diffpy.structure.lattice import Lattice


ALLOW_NORMALIZED_MPDF = False
DEFAULT_MAGNETIC_UISO = 0.01
MAGNETIC_K_COMPONENTS = ("kx", "ky", "kz")
MAGNETIC_MOMENT_COMPONENTS = ("mx", "my", "mz")
MAGNETIC_FIT_PARAMETERS = (
    "ordscale", "parascale", *MAGNETIC_K_COMPONENTS, "theta", "phi", "xi", "umagiso"
)

# Charge states from diffpy.mpdf 1.0.3 getFFparams. The first entry for
# each element is the default; the other entries remain valid alternatives.
_MAGNETIC_ION_CHARGES = {
    "Am": (3, 2, 4, 5, 6, 7),
    "Ce": (2,),
    "Co": (2, 0, 1, 3, 4),
    "Cr": (3, 0, 1, 2, 4),
    "Cu": (2, 0, 1, 3, 4),
    "Dy": (3, 2),
    "Er": (3, 2),
    "Eu": (3, 2),
    "Fe": (2, 0, 1, 3, 4),
    "Gd": (3, 2),
    "Ho": (3, 2),
    "Mn": (2, 0, 1, 3, 4),
    "Mo": (0, 1),
    "Nb": (0, 1),
    "Nd": (3, 2),
    "Ni": (2, 0, 1, 3, 4),
    "Np": (4, 3, 5, 6),
    "Pd": (0, 1),
    "Pr": (3,),
    "Pu": (4, 3, 5, 6),
    "Rh": (0, 1),
    "Ru": (0, 1),
    "Sc": (0, 1, 2),
    "Sm": (3, 2),
    "Tb": (3, 2),
    "Tc": (0, 1),
    "Ti": (3, 0, 1, 2),
    "Tm": (3, 2),
    "U": (4, 3, 5),
    "V": (3, 0, 1, 2, 4),
    "Y": (0,),
    "Yb": (3, 2),
    "Zr": (0, 1),
}

# Use the MnO reference moment for manganese. Unit moments are editable
# starting values for elements without a measured moment in a plain CIF.
DEFAULT_ORDERED_MOMENTS = dict.fromkeys(_MAGNETIC_ION_CHARGES, 1.0)
DEFAULT_ORDERED_MOMENTS["Mn"] = math.hypot(2.31, 2.31, 4.62)


def default_magnetic_moment(ion):
    """Return the starting moment along the a axis for a plain CIF."""
    symbol = re.match(r"[A-Za-z]+", str(ion).strip())
    amplitude = DEFAULT_ORDERED_MOMENTS.get(symbol[0].title(), 1.0) if symbol else 1.0
    return amplitude, 0.0, 0.0


def magnetic_moment_variable(key):
    """Parse a per-site moment variable such as mx(1)."""
    match = re.fullmatch(r"(mx|my|mz)\((\d+)\)", key)
    if match:
        return int(match[2]), MAGNETIC_MOMENT_COMPONENTS.index(match[1])
    return None


def _crystal_axes(lattice):
    """Return the three unit vectors along the crystallographic axes."""
    return lattice.base / numpy.linalg.norm(lattice.base, axis=1)[:, None]


def mcif_site_moments(structure, lattice):
    """Express the imported site moments along the displayed atomic axes."""
    axes = _crystal_axes(lattice)
    moments = {}
    for species in structure.species.values():
        cartesian = (species.avgmom + numpy.sum(species.basisvecs, axis=0)).real
        moment = tuple(map(float, numpy.linalg.solve(axes.T, cartesian)))
        for index in species.strucIdxs:
            moments[int(index) + 1] = moment
    return moments


def default_magnetic_ion(element):
    """Return the default form factor label, or an empty string if unavailable."""
    match = re.fullmatch(r"([A-Za-z]+)(?:(\d+)\+)?", str(element).strip())
    if match is None:
        return ""
    symbol = match[1].title()
    charges = _MAGNETIC_ION_CHARGES.get(symbol)
    if not charges:
        return ""
    charge = int(match[2]) if match[2] is not None else charges[0]
    if charge not in charges:
        charge = charges[0]
    return f"{symbol}{charge}+" if charge else f"{symbol}0"


def is_magnetic_cif(filename):
    """Return whether the phase source uses the MCIF format."""
    return bool(filename and str(filename).lower().endswith(".mcif"))


def read_mcif_parent_basis(filename):
    """Read the basis change and propagation vectors for a 1-k MCIF."""
    from diffpy.mpdf.mciftools import parse_parent_child_transform
    from diffpy.mpdf.simpleparser import SimpleParser

    tags = SimpleParser({}).ReadFile(filename)
    transform = tags["_parent_space_group.child_transform_Pp_abc"][0]
    matrix, _ = parse_parent_child_transform(transform)
    model_k = tuple(
        float(tags.get(f"_cell_wave_vector_{axis}", [0.0])[0]) for axis in "xyz"
    )
    parent_vectors = tags.get("_parent_propagation_vector.kxkykz", ())
    parent_k = numpy.linalg.solve(matrix, model_k)
    if len(parent_vectors) == 1:
        value = str(parent_vectors[0]).strip("[]").replace(",", " ").split()
        if len(value) == 3:
            try:
                parent_k = [float(Fraction(component)) for component in value]
            except (ValueError, ZeroDivisionError):
                pass
    return (
        tuple(tuple(float(coefficient) for coefficient in row) for row in matrix),
        tuple(float(component) for component in parent_k),
        model_k,
    )


def _form_factor_key(ion, atom_index):
    """Convert a phase ion label to a diffpy.mpdf form factor key."""
    from diffpy.mpdf.magutils import getFFparams

    if not ion:
        raise ValueError(f"Magnetic ion is required for atom {atom_index} (for example Mn2+)")
    key = re.sub(r"^(\D+)(\d+)\+$", r"\1\2", str(ion).strip())
    key = re.sub(r"^(\D+)\+(\d+)$", r"\1\2", key)
    if getFFparams(key) == ["none"]:
        raise ValueError(f"No magnetic form factor is available for {ion}")
    return key


def _magnetic_structure_from_phase(phase, selected, ions, radius):
    """Build a collinear magnetic model from the selected sites in a plain CIF."""
    from diffpy.mpdf import MagSpecies, MagStructure

    if phase is None:
        raise ValueError("Load a CIF or MCIF phase before calculating its magnetic PDF")
    if not selected:
        raise ValueError("Select at least one magnetic atom in the phase configuration")
    crystal = Structure(phase)
    sites_by_ion = {}
    for index in sorted(selected):
        if not 1 <= index <= len(phase):
            raise ValueError(f"Magnetic atom {index} is outside the phase")
        atom = phase[index - 1]
        ion = _form_factor_key(ions.get(index), index)
        # A site with an edited or fitted moment needs its own Fourier basis.
        separate = index if index in phase.magnetic_moments else None
        sites_by_ion.setdefault((ion, float(atom.occupancy), separate), []).append(index - 1)

    model = MagStructure(struc=crystal, rmaxAtoms=radius)
    axes = _crystal_axes(crystal.lattice)
    for number, ((ion, occupancy, _), indices) in enumerate(sites_by_ion.items(), start=1):
        species = MagSpecies(
            struc=crystal,
            label=f"{ion}_{number}",
            strucIdxs=indices,
            rmaxAtoms=radius,
            ffparamkey=ion,
            basisvecs=numpy.array([numpy.dot(default_magnetic_moment(ion), axes)]),
            origin=numpy.zeros(3),
            occ=occupancy,
        )
        model.loadSpecies(species)
    return model


def _set_site_moments(structure, moments, lattice):
    """Set edited site moments in Cartesian coordinates for diffpy.mpdf."""
    axes = _crystal_axes(lattice)
    for species in structure.species.values():
        if len(species.strucIdxs) != 1:
            continue
        atom_index = int(species.strucIdxs[0]) + 1
        if atom_index not in moments:
            continue
        vector = numpy.dot(moments[atom_index], axes)
        if getattr(species, "_pdfgui_mcif_fourier", False):
            # Keep the original modulation; adjust the average moment so
            # the specified moment is obtained at the site's phase origin.
            species.avgmom = vector - numpy.sum(species.basisvecs, axis=0).real
        elif len(species.basisvecs) == 2:
            species.basisvecs = numpy.array([vector / 2, vector / 2])
        else:
            species.basisvecs = numpy.array([vector])


def _edited_site_moments(phase):
    if phase is None:
        return {}
    return {
        index: phase.getMagneticMoment(index)
        for index in phase.magnetic_moments
        if phase.hasMagneticMoment(index)
    }


def _make_mpdf_model_arrays(structure):
    """Build the periodic arrays and count each magnetic site as one centre."""
    structure.makeAll()
    for species in structure.species.values():
        if len(species.strucIdxs) > 1:
            sites = species.struc.xyz_cartn[list(species.strucIdxs)]
            species.calcIdxs = [
                int(numpy.argmin(numpy.linalg.norm(species.atoms - site, axis=1)))
                for site in sites
            ]
    structure.makeCalcIdxs()


def get_magnetic_kvector(structure):
    """Read the propagation vector in reciprocal coordinates of the MCIF cell."""
    return tuple(float(k) for k in next(iter(structure.species.values())).kvecs[0])


def set_magnetic_kvector(structure, kvector):
    """Apply a common k vector while keeping the existing real spin model."""
    for species in structure.species.values():
        if len(species.basisvecs) == 1:
            # A real commensurate moment becomes a cosine modulation.
            amplitude = species.basisvecs[0] / 2
            species.basisvecs = numpy.array([amplitude, amplitude.conjugate()])
            # The MCIF loader stores the site origin in fractional coordinates.
            species.origin = species.struc.lattice.cartesian(species.origin)
        species.kvecs = numpy.array([kvector, numpy.negative(kvector)])


def _set_mpdf_lattice(structure, lattice):
    """Update the lattice while keeping spin origins attached to their sites."""
    old_lattice = structure.struc.lattice
    if numpy.array_equal(old_lattice.base, lattice.base):
        return
    for species in structure.species.values():
        if len(species.basisvecs) > 1:
            species.origin = lattice.cartesian(old_lattice.fractional(species.origin))
    structure.struc.lattice = lattice


def _compatible_mpdf_rstep(rstep):
    """Choose a nearby step for which diffpy.mpdf's convolution preserves length."""
    # diffpy.mpdf 1.0.3 slices the Gaussian convolution assuming that
    # arange(-3, 3, rstep) has even length. An odd kernel leaves one extra point.
    count = math.ceil(6.0 / rstep)
    if count % 2 == 0:
        return rstep
    finer = 6.0 / (count + 0.5)
    if count == 1:
        return finer
    coarser = 6.0 / (count - 1)
    if math.ceil(6.0 / coarser) != count - 1:
        coarser = float(numpy.nextafter(coarser, numpy.inf))
    return min((finer, coarser), key=lambda step: abs(step - rstep))


def create_mpdf_model(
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
    kvector=None,
    *,
    phase=None,
):
    """Create an mPDF calculator from an MCIF or selected sites in a phase."""
    try:
        from diffpy.mpdf import MPDFcalculator, create_from_mcif
    except ImportError as error:
        raise ImportError("Magnetic PDF calculation requires diffpy.mpdf") from error

    magnetic_ions = magnetic_ions or {}
    selected = set(magnetic_atoms or ())
    if magnetic_atoms is not None and not selected:
        raise ValueError("Select at least one magnetic atom in the phase configuration")
    calc_rstep = _compatible_mpdf_rstep(rstep)
    calc_rmin, calc_rmax = rmin, rmax
    if calc_rstep != rstep:
        # Keep the requested interval inside the internal grid for interpolation.
        calc_rmin = max(0.0, rmin - calc_rstep)
        calc_rmax = rmax + calc_rstep
    radius = max(float(calc_rmax), 1.0)
    if is_magnetic_cif(mcif):
        if not os.path.isfile(mcif):
            raise ValueError("A readable magnetic CIF (MCIF) file is required")
        magnetic_structure = create_from_mcif(mcif, rmaxAtoms=radius)
        if phase is not None:
            _set_mpdf_lattice(magnetic_structure, Lattice(phase.lattice))
        for species_name, species in list(magnetic_structure.species.items()):
            indices = [int(index) for index in species.strucIdxs]
            if magnetic_atoms is not None:
                indices = [index for index in indices if index + 1 in selected]
            if not indices:
                del magnetic_structure.species[species_name]
                continue
            species.strucIdxs = indices
            species._pdfgui_mcif_fourier = len(species.basisvecs) > 1
            ions = {_form_factor_key(magnetic_ions.get(index + 1), index + 1) for index in indices}
            if len(ions) != 1:
                raise ValueError("Use the same magnetic ion for every atom in one MCIF species")
            species.ffparamkey = ions.pop()
    else:
        magnetic_structure = _magnetic_structure_from_phase(phase, selected, magnetic_ions, radius)
    if not magnetic_structure.species:
        raise ValueError("The MCIF file does not contain selected magnetic atoms")
    if phase is not None:
        magnetic_structure.Uiso = phase.getvar("umagiso")
    if kvector is not None:
        if len(kvector) != 3:
            raise ValueError("The kvector requires three components")
        source_kvector = get_magnetic_kvector(magnetic_structure)
        kvector = tuple(
            source if value is None else value for source, value in zip(source_kvector, kvector)
        )
        if kvector != source_kvector:
            set_magnetic_kvector(magnetic_structure, kvector)
    _make_mpdf_model_arrays(magnetic_structure)
    if not numpy.isfinite(magnetic_structure.spins).all() or not numpy.any(magnetic_structure.spins):
        raise ValueError("The magnetic moments are missing, non-finite, or zero")
    nonzero = numpy.flatnonzero(numpy.linalg.norm(magnetic_structure.spins, axis=1))
    magnetic_structure._pdfgui_direction_reference = magnetic_structure.spins[nonzero[0]].copy()
    moments = _edited_site_moments(phase)
    if moments:
        _set_site_moments(magnetic_structure, moments, phase.getAtomicLattice())
        magnetic_structure.makeSpins()

    calculator = MPDFcalculator(
        magstruc=magnetic_structure,
        rmin=calc_rmin,
        rmax=calc_rmax,
        rstep=calc_rstep,
        qdamp=qdamp,
        qmin=qmin if qmax > 0 else -1.0,
        qmax=qmax if qmax > 0 else -1.0,
    )
    return (
        calculator,
        magnetic_structure,
        numpy.asarray(magnetic_structure.spins).copy(),
        bool(normalized),
    )


def uses_normalized_mpdf(settings):
    """Return the effective output type while the UI choice is unavailable."""
    return ALLOW_NORMALIZED_MPDF and getattr(settings, "mpdf_normalized", False)


def rotate_spins_to_angles(spins, theta_degrees, phi_degrees, reference=None):
    """Rotate the spin configuration using the original model direction as reference."""
    base = numpy.asarray(spins, dtype=float)
    if reference is None:
        nonzero = numpy.flatnonzero(numpy.linalg.norm(base, axis=1))
        if not len(nonzero):
            raise ValueError("The phase has no nonzero magnetic moments")
        reference = base[nonzero[0]]
    reference = reference / numpy.linalg.norm(reference)
    theta, phi = numpy.radians([theta_degrees, phi_degrees])
    target = numpy.array(
        [numpy.sin(theta) * numpy.cos(phi), numpy.sin(theta) * numpy.sin(phi), numpy.cos(theta)]
    )
    cross = numpy.cross(reference, target)
    sine = numpy.linalg.norm(cross)
    cosine = numpy.clip(numpy.dot(reference, target), -1.0, 1.0)
    if sine < 1e-14:
        if cosine > 0:
            return base.copy()
        axis = numpy.cross(reference, [1.0, 0.0, 0.0])
        if numpy.linalg.norm(axis) < 1e-12:
            axis = numpy.cross(reference, [0.0, 1.0, 0.0])
        axis /= numpy.linalg.norm(axis)
        rotation = 2.0 * numpy.outer(axis, axis) - numpy.eye(3)
    else:
        axis = cross / sine
        skew = numpy.array(
            [[0.0, -axis[2], axis[1]], [axis[2], 0.0, -axis[0]], [-axis[1], axis[0], 0.0]]
        )
        rotation = numpy.eye(3) + sine * skew + (1.0 - cosine) * numpy.dot(skew, skew)
    return numpy.dot(base, rotation.T)


def magnetic_fit_function(calculator, initial_spins, normalized, phase, moment_keys=()):
    """Build one refinement function with its own cached spin configuration."""
    structure = calculator.magstruc
    last_kvector = get_magnetic_kvector(structure)
    atomic_lattice = Lattice(phase.getAtomicLattice())
    last_cell = atomic_lattice.abcABG()
    moments = _edited_site_moments(phase)
    fitted_sites = tuple(magnetic_moment_variable(key) for key in moment_keys)
    last_moments = tuple(phase.getvar(key) for key in moment_keys)
    reference = structure._pdfgui_direction_reference

    def magnetic_pdf(ordscale, parascale, kx, ky, kz, theta, phi, xi, umagiso,
                     a, b, c, alpha, beta, gamma, *values):
        nonlocal initial_spins, last_kvector, last_cell, last_moments
        *moment_values, rvalue = values
        cell = (a, b, c, alpha, beta, gamma)
        cell_changed = cell != last_cell
        if cell_changed:
            atomic_lattice.setLatPar(*cell)
            # For a plain CIF the atomic and model lattices have the same basis.
            _set_mpdf_lattice(structure, phase.modelLatticeFromAtomic(Lattice(atomic_lattice)))
            last_cell = cell
        kvector = phase.magneticKVectorToModel((kx, ky, kz))
        kvector_changed = kvector != last_kvector
        if kvector_changed:
            set_magnetic_kvector(structure, kvector)
            last_kvector = kvector
        moment_values = tuple(moment_values)
        moments_changed = moment_values != last_moments
        if moments_changed:
            for (index, axis), value in zip(fitted_sites, moment_values):
                vector = list(moments[index])
                vector[axis] = value
                moments[index] = tuple(vector)
            last_moments = moment_values
        if cell_changed or kvector_changed or moments_changed:
            _set_site_moments(structure, moments, atomic_lattice)
        if cell_changed:
            _make_mpdf_model_arrays(structure)
        elif kvector_changed or moments_changed:
            structure.makeSpins()
        if cell_changed or kvector_changed or moments_changed:
            initial_spins = structure.spins.copy()
        calculator.ordScale = ordscale
        calculator.paraScale = parascale
        structure.corrLength = xi if xi > 0 else 0.0
        # Keep the peak-width calculation finite during unconstrained trial steps.
        structure.Uiso = umagiso if umagiso > 0 else numpy.finfo(float).eps
        structure.spins[:] = rotate_spins_to_angles(initial_spins, theta, phi, reference)
        rcalc, curve = calculator.calc(normalized=normalized)
        return numpy.interp(rvalue, rcalc, curve)

    return magnetic_pdf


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
    kvector=None,
    *,
    ordscale=1.0,
    parascale=1.0,
    phase=None,
):
    """Calculate a magnetic PDF from an MCIF or selected sites in a phase.

    ``magnetic_ions`` maps 1-based phase atom indices to diffpy.mpdf
    form-factor keys, such as ``{1: "Mn2+"}``. The unnormalized ``D(r)``
    is selected by default, matching the quantity commonly measured in
    neutron experiments.
    """
    calculator, structure, spins, _ = create_mpdf_model(
        mcif,
        rmin,
        rmax,
        rstep,
        normalized,
        qmin,
        qmax,
        qdamp,
        magnetic_ions,
        magnetic_atoms,
        kvector=kvector,
        phase=phase,
    )
    calculator.ordScale = ordscale
    calculator.paraScale = parascale
    if phase is not None:
        structure.spins[:] = rotate_spins_to_angles(
            spins, phase.getvar("theta"), phase.getvar("phi"), structure._pdfgui_direction_reference
        )
        structure.corrLength = max(0.0, phase.getvar("xi"))
    r, result = calculator.calc(normalized=normalized)
    if calculator.rstep != rstep:
        requested_r = rmin + numpy.arange(round((rmax - rmin) / rstep) + 1) * rstep
        return requested_r, numpy.interp(requested_r, r, result)
    return numpy.asarray(r), numpy.asarray(result)
