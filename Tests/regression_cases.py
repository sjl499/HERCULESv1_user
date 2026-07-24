"""Regression-case definitions shared by the test runner and documentation."""

from dataclasses import dataclass
from pathlib import Path


TESTS_ROOT = Path(__file__).resolve().parent
DEFAULT_OUTPUT_RTOL = 1e-8
DEFAULT_OUTPUT_ATOL = 1e-10


@dataclass(frozen=True)
class FieldTolerance:
    """Comparison tolerance for one output field and its nested values."""

    path: str
    rtol: float
    atol: float


@dataclass(frozen=True)
class RegressionCase:
    name: str
    path: Path
    description: str
    input_file: str = "HERCULES_input.yml"
    input_version: str = "2"
    timeout_seconds: int = 300
    # These affect detailed output comparisons only; material-mass validation stays strict.
    output_rtol: float | None = None
    output_atol: float | None = None
    field_tolerances: tuple[FieldTolerance, ...] = ()
    negligible_incremental_density: float | None = None
    # Reference structures that may be omitted when an iterative boundary moves
    # slightly between supported compiler platforms.
    optional_reference_outputs: tuple[str, ...] = ()
    comparison_note: str | None = None


def _replace_tolerances(
    tolerances: tuple[FieldTolerance, ...],
    replacements: tuple[FieldTolerance, ...],
) -> tuple[FieldTolerance, ...]:
    """Replace selected paths while preserving the table order in the manifest."""
    replacement_by_path = {tolerance.path: tolerance for tolerance in replacements}
    updated = tuple(
        replacement_by_path.pop(tolerance.path, tolerance) for tolerance in tolerances
    )
    return updated + tuple(replacement_by_path.values())


ROTATING_SINGLE_STRUCTURE_TOLERANCES = (
    # The global iteration can finish at slightly different equilibria on the
    # supported macOS and Linux compiler platforms.
    FieldTolerance("planet.Js", rtol=5e-3, atol=5e-7),
    FieldTolerance("planet.Mout", rtol=3e-6, atol=1e-10),
    FieldTolerance("planet.Lout", rtol=2e-6, atol=1e-10),
    FieldTolerance("planet.Ltot", rtol=2e-6, atol=1e-10),
    FieldTolerance("planet.Mtot", rtol=5e-7, atol=1e-10),
    FieldTolerance("planet.Ucore", rtol=2e-6, atol=1e-10),
    FieldTolerance("planet.Ulayers", rtol=2e-7, atol=1e-10),
    FieldTolerance("planet.amax", rtol=2e-6, atol=1e-10),
    FieldTolerance("planet.aspect", rtol=2e-4, atol=1e-10),
    FieldTolerance("planet.pcore", rtol=2e-6, atol=1e-10),
    FieldTolerance("planet.press", rtol=2e-6, atol=1e-10),
    FieldTolerance("planet.real_rho", rtol=2e-6, atol=1e-10),
    # Spheroid properties are derived from the final iterative structure.
    FieldTolerance("planet.layers", rtol=3e-6, atol=1e-10),
    # Final shape-iteration differences are most visible in these individual values.
    # b is derived from a*xi[-1], so its tolerance reflects the accumulated polar-shape difference.
    FieldTolerance("planet.layers[].b", rtol=2e-4, atol=1e-10),
    FieldTolerance("planet.layers[].xi", rtol=2e-4, atol=1e-10),
    FieldTolerance("planet.layers[].I", rtol=3e-6, atol=1e-10),
    FieldTolerance("planet.layers[].M", rtol=3e-6, atol=1e-10),
    FieldTolerance("planet.layers[].Js", rtol=5e-3, atol=3e-6),
)


MASS_RHO_SCALING_TOLERANCES = _replace_tolerances(
    ROTATING_SINGLE_STRUCTURE_TOLERANCES,
    (
        # Density scaling changes the final integrated potential and layer inertia.
        FieldTolerance("planet.Ulayers", rtol=1e-6, atol=1e-10),
        FieldTolerance("planet.aspect", rtol=2e-4, atol=1e-10),
        FieldTolerance("planet.layers[].I", rtol=3e-6, atol=1e-10),
    ),
)


MASS_RADIUS_SCALING_TOLERANCES = _replace_tolerances(
    ROTATING_SINGLE_STRUCTURE_TOLERANCES,
    (
        # Radius scaling amplifies the final shape and derived layer differences.
        FieldTolerance("planet.Mout", rtol=1e-6, atol=1e-10),
        FieldTolerance("planet.Ulayers", rtol=1e-7, atol=1e-10),
        FieldTolerance("planet.aspect", rtol=1e-6, atol=1e-10),
        FieldTolerance("planet.layers[].xi", rtol=3e-5, atol=1e-10),
        FieldTolerance("planet.layers[].I", rtol=1e-6, atol=1e-10),
        FieldTolerance("planet.layers[].M", rtol=1e-6, atol=1e-10),
        FieldTolerance("planet.Ltot", rtol=5e-8, atol=1e-10),
        FieldTolerance("planet.layers[].Vol", rtol=1e-6, atol=1e-10),
        # The final pressure-density profile is sensitive to radius updates.
        FieldTolerance("planet.pcore", rtol=1e-7, atol=1e-10),
        FieldTolerance("planet.press", rtol=3e-7, atol=1e-10),
        FieldTolerance("planet.real_rho", rtol=1e-7, atol=1e-10),
    ),
)


THERMAL_PROFILE_TOLERANCES = _replace_tolerances(
    ROTATING_SINGLE_STRUCTURE_TOLERANCES,
    (
        # The M-S inversion has additional cross-platform thermodynamic variation.
        FieldTolerance("planet.Mout", rtol=2e-6, atol=1e-10),
        FieldTolerance("planet.E", rtol=5e-7, atol=1e-10),
        FieldTolerance("planet.Mint_materials", rtol=3e-6, atol=1e-10),
        FieldTolerance("planet.S", rtol=1e-6, atol=1e-10),
        FieldTolerance("planet.T", rtol=2e-6, atol=1e-10),
        # The M-S inversion amplifies final potential and layer-shape differences.
        FieldTolerance("planet.Ucore", rtol=5e-8, atol=1e-10),
        FieldTolerance("planet.Ulayers", rtol=3e-7, atol=1e-10),
        FieldTolerance("planet.layers", rtol=3e-6, atol=1e-10),
        FieldTolerance("planet.layers[].xi", rtol=1e-4, atol=1e-10),
        FieldTolerance("planet.layers[].I", rtol=1e-5, atol=1e-10),
        FieldTolerance("planet.layers[].M", rtol=1e-5, atol=1e-10),
    ),
)


NEAR_COROL_TOLERANCES = (
    # Near CoRoL, high-order individual spheroid moments amplify small shape differences.
    FieldTolerance("planet.layers[].Js", rtol=5e-3, atol=5e-7),
    # The angular-momentum distribution changes as neighbouring spheroids approach contact.
    FieldTolerance("planet.Lout", rtol=3e-3, atol=5e-8),
)


CASES = (
    RegressionCase(
        name="single_structure/simple_rho-p_profile",
        path=TESTS_ROOT / "single_structure" / "simple_rho-p_profile",
        description=(
            "The most basic single-structure run. An 11-layer, two-material single structure using rho-p profiles "
            "for forsterite and iron."
        ),
        field_tolerances=ROTATING_SINGLE_STRUCTURE_TOLERANCES,
        comparison_note=(
            "Field-specific tolerances bound the macOS/Linux variation in the "
            "global iteration, including the sensitive final shape. All other "
            "output fields use the standard tolerance."
        ),
    ),
    RegressionCase(
        name="single_structure/mass_conservation_rho_scaling",
        path=TESTS_ROOT / "single_structure" / "mass_conservation_rho_scaling",
        description=(
            "An 11-layer, two-material single structure that tests mass "
            "conservation by scaling the density of the spheroids "
            "(flag_Mconc=1), using rho-p profiles for forsterite and iron."
        ),
        field_tolerances=MASS_RHO_SCALING_TOLERANCES,
        comparison_note=(
            "Density scaling has field-specific tolerances for the integrated "
            "potential, final shape, and layer properties. All other output "
            "fields use the standard or listed field-specific tolerance."
        ),
    ),
    RegressionCase(
        name="single_structure/mass_conservation_radius_scaling",
        path=TESTS_ROOT / "single_structure" / "mass_conservation_radius_scaling",
        description=(
            "An 11-layer, two-material single structure that tests mass "
            "conservation by scaling the radius of the spheroids "
            "(flag_Mconc=2), using rho-p profiles for forsterite and iron."
        ),
        field_tolerances=MASS_RADIUS_SCALING_TOLERANCES,
        comparison_note=(
            "The additional field-specific tolerances are limited to radius "
            "scaling, including its final pressure-density profile, which is more "
            "sensitive to final shape differences. All other output fields use "
            "the standard or listed tolerance."
        ),
    ),
    RegressionCase(
        name="single_structure/M-S_thermal_profiles",
        path=TESTS_ROOT / "single_structure" / "M-S_thermal_profiles",
        description=(
            "A test for the flag_thermo_profile=1 case where the thermal profile is given by an M-S relation. "
            "In this case, the body is a terrestrial planet with the thermal profile just after a giant impact. "
        ),
        field_tolerances=THERMAL_PROFILE_TOLERANCES,
        comparison_note=(
            "Integrated, thermal-profile, and spheroid-structure quantities have "
            "field-specific tolerances for compiler-platform variation. The M-S "
            "inversion is particularly sensitive to final layer-shape differences, "
            "so its layer integrals have separate bounds. All other output fields "
            "use the standard tolerance."
        ),
    ),
    RegressionCase(
        name="single_structure/initialization_from_structure",
        path=TESTS_ROOT / "single_structure" / "initialization_from_structure",
        description=(
            "Testing the initialization of a body from a previous HERCULES file. Uses standard output from mass_conservation_radius_scaling test but setting different AM"
        ),
        output_rtol=2e-6,
        output_atol=2e-8,
        comparison_note=(
            "Detailed restart profiles can vary at approximately 1e-6 between "
            "compiler platforms. The strict material-mass validation is unchanged."
        ),
    ),
    RegressionCase(
        name="Arrays/AM_arrays",
        path=TESTS_ROOT / "Arrays" / "AM_arrays",
        description=(
            "Test for the automatic generation of arrays of planets "
            "with different angular momentum."
        ),
        output_rtol=5e-4,
        output_atol=1e-6,
        comparison_note=(
            "Detailed profiles in AM arrays are sensitive to compiler and "
            "optimisation-level numerical differences, particularly for small "
            "higher-order gravitational moments. The strict material-mass "
            "validation is unchanged."
        ),
    ),
    RegressionCase(
        name="Arrays/Mass_arrays",
        path=TESTS_ROOT / "Arrays" / "Mass_arrays",
        description=(
            "Test for the automatic generation of arrays of planets "
            "with different masses."
        ),
        output_rtol=5e-4,
        output_atol=1e-6,
        comparison_note=(
            "Detailed profiles in mass arrays are sensitive to compiler and "
            "optimisation-level numerical differences. The strict material-mass "
            "validation is unchanged."
        ),
    ),
    RegressionCase(
        name="Arrays/AM_array_CoRoL_find",
        path=TESTS_ROOT / "Arrays" / "AM_array_CoRoL_find",
        description=(
            "Test automatic step reduction in AM arrays to find CoRoL"
        ),
        output_rtol=5e-4,
        output_atol=5e-8,
        field_tolerances=NEAR_COROL_TOLERANCES,
        negligible_incremental_density=1e-12,
        optional_reference_outputs=("AM_CoRoL_test_L2.80625_final",),
        comparison_note=(
            "Near-CoRoL calculations use field-specific tolerances for "
            "individual spheroid gravitational moments and the angular-momentum "
            "distribution. A spheroid with an "
            "incremental density below 1e-12 kg m^-3 is numerically negligible, "
            "so its derived mass and moment of inertia are not compared. The "
            "strict material-mass validation is unchanged. The final "
            "L2.80625 reference structure is optional because its success is "
            "sensitive to the CoRoL iteration boundary."
        ),
    ),
)
