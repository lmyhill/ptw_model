"""A small, configurable Preston–Tonks–Wallace strength-curve generator."""

import argparse
import csv
import itertools
import json
import math
from pathlib import Path
import xml.sax.saxutils as xml_utils


def _number(value, name, *, minimum=None, strict=False):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a number")
    value = float(value)
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite")
    if minimum is not None and (value <= minimum if strict else value < minimum):
        operator = "greater than" if strict else "at least"
        raise ValueError(f"{name} must be {operator} {minimum}")
    return value


def flow_stress(plastic_strain, material, temperature, strain_rate):
    """Return PTW flow stress using the thermal-activation PTW relation.

    The PTW yield and saturation stresses are rate/temperature dependent.
    Plastic-strain hardening/softening relaxes exponentially from yield to
    saturation. All stress parameters use the same units; temperature is K.
    """
    temperature = _number(temperature, "temperature", minimum=0)
    strain_rate = _number(strain_rate, "strain_rate", minimum=0, strict=True)
    plastic_strain = _number(plastic_strain, "plastic_strain", minimum=0)
    melting_temperature = _number(material["melting_temperature"], "melting_temperature", minimum=0, strict=True)
    reference_rate = _number(material["reference_strain_rate"], "reference_strain_rate", minimum=0, strict=True)
    kappa = _number(material["kappa"], "kappa", minimum=0)
    rate_term = kappa * temperature / melting_temperature * math.log(reference_rate / strain_rate)
    yield_stress = material["yield_strength_initial"] - (
        material["yield_strength_initial"] - material["yield_strength_saturation"]
    ) * math.erf(rate_term)
    saturation_stress = material["saturation_strength_initial"] - (
        material["saturation_strength_initial"] - material["saturation_strength_saturation"]
    ) * math.erf(rate_term)
    beta = material["beta0"] - material["beta1"] * math.log(strain_rate / reference_rate)
    beta = max(beta, 0.0)
    stress = saturation_stress + (yield_stress - saturation_stress) * math.exp(-beta * plastic_strain)
    return max(0.0, stress)


def validate_config(config):
    if not isinstance(config, dict):
        raise ValueError("configuration must be a JSON object")
    material = config.get("material")
    simulation = config.get("simulation")
    if not isinstance(material, dict) or not isinstance(simulation, dict):
        raise ValueError("configuration must contain material and simulation objects")

    material_requirements = {
        "youngs_modulus": (0, True),
        "melting_temperature": (0, True),
        "reference_strain_rate": (0, True),
        "yield_strength_initial": (0, False),
        "yield_strength_saturation": (0, False),
        "saturation_strength_initial": (0, False),
        "saturation_strength_saturation": (0, False),
        "kappa": (0, False),
        "beta0": (0, True),
        "beta1": (0, False),
    }
    for key, (minimum, strict) in material_requirements.items():
        if key not in material:
            raise ValueError(f"material.{key} is required")
        material[key] = _number(material[key], f"material.{key}", minimum=minimum, strict=strict)
    if material["yield_strength_initial"] < material["saturation_strength_initial"]:
        raise ValueError("material.yield_strength_initial must be at least material.saturation_strength_initial")
    if material["yield_strength_saturation"] < material["saturation_strength_saturation"]:
        raise ValueError("material.yield_strength_saturation must be at least material.saturation_strength_saturation")

    for key, minimum, strict in (
        ("temperature", 0, False),
        ("strain_rate", 0, True),
        ("maximum_plastic_strain", 0, False),
    ):
        if key not in simulation:
            raise ValueError(f"simulation.{key} is required")
        simulation[key] = _number(simulation[key], f"simulation.{key}", minimum=minimum, strict=strict)
    steps = simulation.get("steps")
    if isinstance(steps, bool) or not isinstance(steps, int) or steps < 1:
        raise ValueError("simulation.steps must be a positive integer")
    sweep = config.get("sweep", {})
    if not isinstance(sweep, dict):
        raise ValueError("sweep must be a JSON object")
    for key, values in sweep.items():
        section, separator, parameter = key.partition(".")
        if not separator or section not in ("material", "simulation"):
            raise ValueError(f"invalid sweep parameter {key!r}; use material.name or simulation.name")
        if parameter not in (material if section == "material" else simulation):
            raise ValueError(f"unknown sweep parameter {key!r}")
        if not isinstance(values, list) or not values:
            raise ValueError(f"sweep.{key} must be a non-empty array")
    return config


def stress_strain_curve(config):
    """Generate total-strain/stress points including an elastic loading leg."""
    validate_config(config)
    material = config["material"]
    simulation = config["simulation"]
    steps = simulation["steps"]
    elastic_modulus = material["youngs_modulus"]
    yield_stress = flow_stress(0.0, material, simulation["temperature"], simulation["strain_rate"])
    points = [{"strain": 0.0, "plastic_strain": 0.0, "stress": 0.0}]
    points.append({
        "strain": yield_stress / elastic_modulus,
        "plastic_strain": 0.0,
        "stress": yield_stress,
    })
    for index in range(1, steps + 1):
        plastic_strain = simulation["maximum_plastic_strain"] * index / steps
        stress = flow_stress(plastic_strain, material, simulation["temperature"], simulation["strain_rate"])
        points.append({
            "strain": plastic_strain + stress / elastic_modulus,
            "plastic_strain": plastic_strain,
            "stress": stress,
        })
    return points


def expand_sweep(config):
    """Yield (run number, configuration) pairs for the Cartesian sweep."""
    validate_config(config)
    sweep = config.get("sweep", {})
    if not sweep:
        yield 1, config
        return
    keys = list(sweep)
    for run_number, values in enumerate(itertools.product(*(sweep[key] for key in keys)), start=1):
        run_config = json.loads(json.dumps(config))
        for key, value in zip(keys, values):
            section, parameter = key.split(".", 1)
            run_config[section][parameter] = value
        run_config["sweep"] = {}
        validate_config(run_config)
        yield run_number, run_config


def _plot_svg(curves, destination, title):
    width, height = 800, 520
    left, right, top, bottom = 78, 28, 48, 68
    all_points = [point for _, points in curves for point in points]
    x_max = max((point["strain"] for point in all_points), default=1.0) or 1.0
    y_max = max((point["stress"] for point in all_points), default=1.0) or 1.0
    x_max *= 1.05
    y_max *= 1.05

    def x_pixel(value):
        return left + value / x_max * (width - left - right)

    def y_pixel(value):
        return height - bottom - value / y_max * (height - top - bottom)

    colors = ("#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#17becf")
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="28" text-anchor="middle" font-family="sans-serif" font-size="17">{xml_utils.escape(title)}</text>',
        f'<line x1="{left}" y1="{height-bottom}" x2="{width-right}" y2="{height-bottom}" stroke="black"/>',
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{height-bottom}" stroke="black"/>',
        f'<text x="{(left + width - right) / 2}" y="{height - 20}" text-anchor="middle" font-family="sans-serif">Total strain</text>',
        f'<text transform="translate(20 {(top + height - bottom) / 2}) rotate(-90)" text-anchor="middle" font-family="sans-serif">Stress</text>',
    ]
    for tick in range(6):
        x_value, y_value = x_max * tick / 5, y_max * tick / 5
        x, y = x_pixel(x_value), y_pixel(y_value)
        svg.extend((
            f'<line x1="{x:.2f}" y1="{height-bottom}" x2="{x:.2f}" y2="{height-bottom+5}" stroke="black"/>',
            f'<text x="{x:.2f}" y="{height-bottom+22}" text-anchor="middle" font-family="sans-serif" font-size="11">{x_value:.4g}</text>',
            f'<line x1="{left-5}" y1="{y:.2f}" x2="{left}" y2="{y:.2f}" stroke="black"/>',
            f'<text x="{left-9}" y="{y+4:.2f}" text-anchor="end" font-family="sans-serif" font-size="11">{y_value:.4g}</text>',
        ))
    for curve_index, (label, points) in enumerate(curves):
        path_data = " ".join(
            f'{"M" if index == 0 else "L"} {x_pixel(point["strain"]):.2f} {y_pixel(point["stress"]):.2f}'
            for index, point in enumerate(points)
        )
        svg.append(f'<path d="{path_data}" fill="none" stroke="{colors[curve_index % len(colors)]}" stroke-width="2"/>')
        legend_y = top + 16 * (curve_index + 1)
        svg.append(f'<text x="{width-right-4}" y="{legend_y}" text-anchor="end" font-family="sans-serif" font-size="11">{xml_utils.escape(label)}</text>')
    svg.append("</svg>")
    destination.write_text("\n".join(svg), encoding="utf-8")


def run(config_path):
    config_path = Path(config_path)
    config = json.loads(config_path.read_text(encoding="utf-8"))
    validate_config(config)
    output_directory = Path(config.get("output_directory", "output"))
    output_directory.mkdir(parents=True, exist_ok=True)
    runs = list(expand_sweep(config))
    curves = []
    manifest = []
    for run_number, run_config in runs:
        label = f"run_{run_number:03d}"
        points = stress_strain_curve(run_config)
        csv_path = output_directory / f"{label}.csv"
        with csv_path.open("w", newline="", encoding="utf-8") as csv_file:
            writer = csv.DictWriter(csv_file, fieldnames=("strain", "plastic_strain", "stress"))
            writer.writeheader()
            writer.writerows(points)
        _plot_svg(
            [(label, points)],
            output_directory / f"{label}.svg",
            f"PTW stress–strain curve ({label})",
        )
        curves.append((label, points))
        manifest.append({
            "run": label,
            "material": run_config["material"],
            "simulation": run_config["simulation"],
            "csv": csv_path.name,
            "plot": f"{label}.svg",
        })
    _plot_svg(curves, output_directory / "stress_strain_sweep.svg", "PTW stress–strain sweep")
    (output_directory / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return output_directory


def main(argv=None):
    parser = argparse.ArgumentParser(description="Generate PTW stress–strain curves and parameter sweeps.")
    parser.add_argument("--config", default="config.json", help="path to the JSON configuration file")
    arguments = parser.parse_args(argv)
    try:
        output_directory = run(arguments.config)
    except (OSError, json.JSONDecodeError, ValueError, KeyError) as error:
        parser.error(str(error))
    print(f"Wrote PTW data and plots to {output_directory}")


if __name__ == "__main__":
    main()
