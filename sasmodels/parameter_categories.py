"""
Parameter names used by the sasmodels models, grouped by the quantity they
describe.

When writing a new model, look here for an existing name before inventing
a new one.  If your model needs a new name, add it to the right category;
the reviewer will check that it is really needed.  A test checks that every
parameter of every model appears below, and that every name below is still
used by at least one model.

Vector parameters are listed by their base name, so ``thickness[n]`` is
listed as ``thickness``.

Use ``python -m sasmodels.list_pars -v`` to see which models use each name.
"""

CATEGORIES = {
    "scattering length density": [
        "sld", "sld_solvent", "sld_core", "sld_shell", "sld_a", "sld_b",
        "sld_c", "sld_face", "sld_rim", "sld_head", "sld_layer", "sld_corona",
        "sld_string", "sld_block", "sld_lg", "sld_sm", "sld_in", "sld_out",
    ],
    "magnetism": [
        "nuc_sld_core", "nuc_sld_shell", "nuc_sld_solvent",
        "mag_sld_core", "mag_sld_shell", "mag_sld_solvent", "hk_sld_core",
        "Ms", "Hi", "D", "up_i", "up_f",
    ],
    "radius": [
        "radius", "radius_core", "radius_polar", "radius_equatorial",
        "radius_equat_core", "radius_equat_major", "radius_equat_minor",
        "radius_minor", "radius_a", "radius_average", "radius_bell",
        "radius_cap", "radius_cluster", "radius_lg", "radius_sm",
        "radius_effective",
    ],
    "radius of gyration": [
        "rg", "rg_cluster", "rg_primary", "rg_squared",
    ],
    "length": [
        "length", "length_a", "length_b", "length_c", "length_head",
        "length_tail", "kuhn_length", "monomer_length", "edge_sep", "b",
    ],
    "thickness": [
        "thickness", "thick_core", "thick_face", "thick_layer", "thick_rim",
        "thick_rim_a", "thick_rim_b", "thick_rim_c", "thick_shell",
        "thick_solvent", "thick_string",
    ],
    "interface": [
        "interface", "fuzziness", "second_moment", "penetration", "nu",
        "shape",
    ],
    "shape and aspect ratio": [
        "axis_ratio", "b2a_ratio", "c2a_ratio", "x_core", "x_polar_shell",
        "core_nu", "shell_nu", "exponent_p", "truncation",
    ],
    "correlation length": [
        "cor_length", "cor_length_dynamic", "cor_length_static",
        "correlation_length", "xi", "lorentz_length_1", "lorentz_length_2",
        "cutoff_length",
    ],
    "d-spacing": [
        "d", "d_spacing", "dnn",
    ],
    "d-spacing distortion": [
        "d_factor", "sigma_d", "Caille_parameter",
    ],
    "dimension": [
        "fractal_dim", "fractal_dim_mass", "fractal_dim_surf", "s",
    ],
    "exponent": [
        "porod_exp", "power", "power_1", "power_2", "lorentz_exp",
        "lorentz_exp_1", "lorentz_exp_2", "width_exp", "shape_exp", "gamma",
    ],
    "scale": [
        "i_zero", "coefficent_1", "gauss_scale", "guinier_scale",
        "lorentz_scale", "lorentz_scale_1", "lorentz_scale_2", "peak_scale",
        "porod_scale", "power_law_scale", "G", "B",
    ],
    "characteristic q and width": [
        "peak_pos", "q_0", "crossover", "peak_hwhm",
    ],
    "number": [
        "n", "n_shells", "n_aggreg", "n_sides", "n_stacking", "n_steps",
        "num_pearls", "arms", "Nlayers", "level", "N",
    ],
    "volume fraction": [
        "volfraction", "volfraction_a", "volfraction_lg", "volfraction_sm",
        "Phi", "surface_fraction",
    ],
    "concentration": [
        "concentration_salt", "salt_concentration", "polymer_concentration",
        "ndensity", "adsorbed_amount", "density_shell",
    ],
    "volume": [
        "v_core", "v_corona", "v",
    ],
    "interaction": [
        "charge", "temperature", "dielectconst", "bjerrum_length",
        "ionization_degree",
        "stickiness", "perturb", "welldepth", "wellwidth", "virial_param",
        "k1", "k2", "z1", "z2", "K12", "K13", "K14", "K23", "K24", "K34",
    ],
    "orientation": [
        "theta", "phi", "psi",
    ],
    "polydispersity": [
        "polydispersity", "radius_cluster_sigma_relative",
    ],
    "model specific": [
        "case_num", "L", "intercept", "slope", "d_penetration",
        "contrast_factor", "w_f",
    ],
    # The same name means different things in different models.
    #   A: exchange stiffness (micromagnetic_FF_3D), decay rate (onion)
    #   alpha, beta: curvature (pringle), field angles (micromagnetic_FF_3D)
    #   sigma: peak width in 1/Ang (gaussian_peak), roughness in Ang
    #          (core_shell_bicelle_elliptical_belt_rough)
    "reused names": [
        "A", "alpha", "beta", "sigma",
    ],
}


def _base_name(name):
    return name.split("[")[0]


def check_categories():
    """
    Return (missing, unused): parameter names used by a model but not listed
    in CATEGORIES, and names listed in CATEGORIES that no model uses.
    """
    from .core import list_models, load_model_info

    listed = {name for names in CATEGORIES.values() for name in names}
    used = {}
    for model in list_models():
        info = load_model_info(model)
        for par in info.parameters.kernel_parameters:
            used.setdefault(_base_name(par.name), []).append(model)
    missing = {name: models for name, models in used.items()
               if name not in listed}
    unused = sorted(listed - set(used))
    return missing, unused


def test_parameter_categories():
    missing, unused = check_categories()
    lines = [f"{name} (used by {', '.join(models)})"
             for name, models in sorted(missing.items())]
    assert not missing, (
        "Parameters not listed in sasmodels/parameter_categories.py:\n  "
        + "\n  ".join(lines)
        + "\nAdd each one to a category, or rename it to match an existing"
        " parameter.")
    assert not unused, (
        "Names in sasmodels/parameter_categories.py that no model uses: "
        + ", ".join(unused))


def make_rst():
    """Return the categories as a reStructuredText definition list."""
    lines = []
    for category, names in CATEGORIES.items():
        lines.append(category)
        lines.append("    " + ", ".join(f"``{name}``" for name in names))
        lines.append("")
    return "\n".join(lines)
