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
    # Cases used as stable fixtures by input-validation tests.
    validation_tags: tuple[str, ...] = ()
    comparison_note: str | None = None
    # Start-file fixture used to verify material-by-material restart resampling.
    restart_resampling_source: str | None = None


AM_ARRAY_TOLERANCES = (
    # Values calibrated from the 2026-07-23 macOS/Linux comparison. The
    # defaults remain in force for all fields not listed here.
    FieldTolerance("planet.E", rtol=1e-6, atol=1e-10),
    FieldTolerance("planet.Js", rtol=1e-8, atol=2e-7),
    FieldTolerance("planet.Lout", rtol=2e-6, atol=1e-10),
    FieldTolerance("planet.Mint_materials", rtol=2e-6, atol=1e-10),
    FieldTolerance("planet.Mout", rtol=1e-6, atol=1e-10),
    FieldTolerance("planet.S", rtol=3e-7, atol=1e-10),
    FieldTolerance("planet.T", rtol=1e-6, atol=1e-10),
    FieldTolerance("planet.Ulayers", rtol=1e-7, atol=1e-10),
    FieldTolerance("planet.amax", rtol=2e-7, atol=1e-10),
    FieldTolerance("planet.aspect", rtol=2e-8, atol=1e-10),
    FieldTolerance("planet.layers[].I", rtol=2e-6, atol=1e-10),
    FieldTolerance("planet.layers[].Js", rtol=1e-8, atol=5e-7),
    FieldTolerance("planet.layers[].M", rtol=2e-6, atol=1e-10),
    FieldTolerance("planet.layers[].Vol", rtol=5e-7, atol=1e-10),
    FieldTolerance("planet.layers[].a", rtol=2e-7, atol=1e-10),
    FieldTolerance("planet.layers[].b", rtol=2e-7, atol=1e-10),
    FieldTolerance("planet.layers[].rho", rtol=2e-6, atol=1e-10),
    FieldTolerance("planet.layers[].xi", rtol=2e-5, atol=1e-10),
    FieldTolerance("planet.pcore", rtol=1e-7, atol=1e-10),
    FieldTolerance("planet.press", rtol=2e-6, atol=1e-10),
    FieldTolerance("planet.real_rho", rtol=2e-6, atol=1e-10),
)


SIMPLE_RHO_P_TOLERANCES = (
    # The final spheroid shape and low-order individual moments show small
    # supported compiler-level variation in the baseline rho-p calculation.
    FieldTolerance("planet.aspect", rtol=2e-7, atol=1e-10),
    FieldTolerance("planet.layers[].Js", rtol=1e-8, atol=1e-9),
    FieldTolerance("planet.layers[].b", rtol=2e-7, atol=1e-10),
    FieldTolerance("planet.layers[].xi", rtol=2e-7, atol=1e-10),
)


MASS_ARRAY_TOLERANCES = (
    # Current supported compiler variation is limited to small high-order
    # spheroid moments and the final outer-surface shape values.
    FieldTolerance("planet.layers[].Js", rtol=1e-8, atol=2e-9),
    FieldTolerance("planet.layers[].b", rtol=1e-6, atol=1e-10),
    FieldTolerance("planet.layers[].xi", rtol=1e-6, atol=1e-10),
)


THERMAL_PROFILE_TOLERANCES = (
    # The M-S inversion amplifies small cross-platform differences in the
    # final spheroid shape and its high-order gravitational moments.
    FieldTolerance("planet.layers[].Js", rtol=1e-8, atol=2e-9),
    FieldTolerance("planet.layers[].b", rtol=1e-6, atol=1e-10),
    FieldTolerance("planet.layers[].xi", rtol=1e-6, atol=1e-10),
)


MASS_RHO_SCALING_TOLERANCES = (
    # Density scaling makes the converged outer-surface shape weakly sensitive
    # to supported compiler-level floating-point variation.
    FieldTolerance("planet.Js", rtol=1e-8, atol=2e-9),
    FieldTolerance("planet.aspect", rtol=5e-7, atol=1e-10),
    FieldTolerance("planet.layers[].Js", rtol=1e-8, atol=2e-9),
    FieldTolerance("planet.layers[].b", rtol=5e-7, atol=1e-10),
    FieldTolerance("planet.layers[].xi", rtol=5e-7, atol=1e-10),
)


MASS_RADIUS_SCALING_TOLERANCES = (
    # Radius scaling has a smaller but still measurable final-shape variation
    # between the supported compiler platforms.
    FieldTolerance("planet.Js", rtol=1e-8, atol=1e-9),
    FieldTolerance("planet.aspect", rtol=2e-7, atol=1e-10),
    FieldTolerance("planet.layers[].Js", rtol=1e-8, atol=1e-8),
    FieldTolerance("planet.layers[].b", rtol=2e-7, atol=1e-10),
    FieldTolerance("planet.layers[].xi", rtol=2.5e-7, atol=1e-10),
)


INITIALIZATION_TOLERANCES = (
    # Restart structures preserve their integrated values, but their final
    # spheroid shapes vary slightly between supported compiler platforms.
    FieldTolerance("planet.layers[].xi", rtol=5e-8, atol=1e-10),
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
        field_tolerances=SIMPLE_RHO_P_TOLERANCES,
        validation_tags=("input_validation_baseline",),
        comparison_note=(
            "Final spheroid shape and low-order individual gravitational "
            "moments use field-specific tolerances for compiler-level "
            "variation. All other output fields use the standard tolerance."
        ),
    ),
    RegressionCase(
        name="single_structure/mass_conservation_rho_scaling",
        path=TESTS_ROOT / "single_structure" / "mass_conservation_rho_scaling",
        description=(
            "A 7-layer, two-material single structure that tests mass "
            "conservation by scaling the density of the spheroids "
            "(flag_Mconc=1), using rho-p profiles for forsterite and iron."
        ),
        field_tolerances=MASS_RHO_SCALING_TOLERANCES,
        validation_tags=("input_validation_mass_conservation",),
        comparison_note=(
            "Low-order gravitational moments and the final spheroid shape "
            "use field-specific tolerances for density-scaling variation. "
            "All other output fields use the standard tolerance."
        ),
    ),
    RegressionCase(
        name="single_structure/mass_conservation_radius_scaling",
        path=TESTS_ROOT / "single_structure" / "mass_conservation_radius_scaling",
        description=(
            "A 7-layer, two-material single structure that tests mass "
            "conservation by scaling the radius of the spheroids "
            "(flag_Mconc=2), using rho-p profiles for forsterite and iron."
        ),
        field_tolerances=MASS_RADIUS_SCALING_TOLERANCES,
        comparison_note=(
            "Low-order gravitational moments and the final spheroid shape "
            "use field-specific tolerances for radius-scaling variation. "
            "All other output fields use the standard tolerance."
        ),
    ),
    RegressionCase(
        name="single_structure/constant_material_density_initialization",
        path=TESTS_ROOT / "single_structure" / "constant_material_density_initialization",
        description=(
            "A 7-layer, two-material radius-scaling calculation initialized "
            "with constant absolute density in each material layer "
            "(flag_start=2). The initial structure checks the material masses, "
            "physical densities, and density increments explicitly."
        ),
        field_tolerances=MASS_RADIUS_SCALING_TOLERANCES,
        comparison_note=(
            "The calculation uses the same field-specific tolerances as the "
            "radius-scaling mass-conservation case. The initial structure is "
            "also checked directly for constant physical density within each "
            "material layer."
        ),
    ),
    RegressionCase(
        name="single_structure/M-S_thermal_profiles",
        path=TESTS_ROOT / "single_structure" / "M-S_thermal_profiles",
        description=(
            "A 7-layer test for the flag_thermo_profile=1 case where the thermal profile is given by an M-S relation. "
            "In this case, the body is a terrestrial planet with the thermal profile just after a giant impact. "
        ),
        field_tolerances=THERMAL_PROFILE_TOLERANCES,
        comparison_note=(
            "Final spheroid shape and small high-order gravitational moments "
            "have field-specific tolerances for M-S inversion variation. All "
            "other output fields use the standard tolerance."
        ),
    ),
    RegressionCase(
        name="single_structure/initialization_from_structure",
        path=TESTS_ROOT / "single_structure" / "initialization_from_structure",
        description=(
            "Tests restart from a 21-layer, Nmu=1000, kmax=8 radius-scaling structure, then recalculates it with 20 layers ([12,8]), Nmu=567, kmax=4 and a different AM."
        ),
        field_tolerances=INITIALIZATION_TOLERANCES,
        restart_resampling_source=(
            "mass_conc_radius_scaling_L0_N21_Nm1000_k8_f020_p10_l0.92_0.1_2_final"
        ),
        comparison_note=(
            "Restarted calculations use a field-specific tolerance for the "
            "final spheroid shape. All other output fields use the standard "
            "tolerance."
        ),
    ),
    RegressionCase(
        name="Arrays/AM_arrays",
        path=TESTS_ROOT / "Arrays" / "AM_arrays",
        description=(
            "A 7-layer test for the automatic generation of arrays of planets "
            "with different angular momentum."
        ),
        field_tolerances=AM_ARRAY_TOLERANCES,
        comparison_note=(
            "The listed field-specific tolerances are calibrated from the "
            "macOS/Linux comparison with Nmu=1000 and xi_toll=1e-9. Small "
            "higher-order gravitational moments use absolute tolerances; all "
            "other output fields use the standard tolerance."
        ),
    ),
    RegressionCase(
        name="Arrays/Mass_arrays",
        path=TESTS_ROOT / "Arrays" / "Mass_arrays",
        description=(
            "A 7-layer test for the automatic generation of arrays of planets "
            "with different masses."
        ),
        field_tolerances=MASS_ARRAY_TOLERANCES,
        comparison_note=(
            "Small high-order spheroid gravitational moments use an absolute "
            "tolerance and the final outer-surface shape has a field-specific "
            "relative tolerance. All other output fields use the standard "
            "tolerance."
        ),
    ),
    RegressionCase(
        name="Arrays/AM_array_CoRoL_find",
        path=TESTS_ROOT / "Arrays" / "AM_array_CoRoL_find",
        description=(
            "A 14-layer test of automatic AM-step reduction near CoRoL, initialized from a saved L=1.5 L_EM structure."
        ),
        output_rtol=5e-4,
        output_atol=5e-8,
        field_tolerances=NEAR_COROL_TOLERANCES,
        negligible_incremental_density=1e-12,
        comparison_note=(
            "Near-CoRoL calculations use field-specific tolerances for "
            "individual spheroid gravitational moments and the angular-momentum "
            "distribution. A spheroid with an "
            "incremental density below 1e-12 kg m^-3 is numerically negligible, "
            "so its derived mass and moment of inertia are not compared. The "
            "strict material-mass validation is unchanged. Its broader profile "
            "tolerance is retained until a calibration artifact is available for "
            "this reduced near-CoRoL fixture."
        ),
    ),
)
