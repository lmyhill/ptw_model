# ptw_model

Generate stress–strain curves and parameter-sweep datasets with a
Preston–Tonks–Wallace (PTW) strength formulation. The implementation uses
Python's standard library; no package installation is required.

## Run

Edit [`config.json`](config.json) and run:

```sh
python ptw_model.py
```

Use another config file with `python ptw_model.py --config path/to/config.json`.
The material's stress parameters and Young's modulus must use consistent
units (the example uses MPa); temperature is in K and strain rate in s⁻¹.

The config contains:

- `material`: elastic modulus, PTW constants, and melting temperature.
- `simulation`: temperature, strain rate, maximum plastic strain, and number
  of plastic-strain intervals.
- `sweep`: optional mapping from `material.name` or `simulation.name` to a
  non-empty list of values. Every Cartesian combination is run. Use `{}` for a
  single curve.
- `output_directory`: destination for generated files.

The rate- and temperature-dependent initial yield and saturation strengths are
computed as

```text
S = S0 - (S0 - S∞) erf(κ (T/Tm) ln(ε̇0/ε̇))
```

using the yield (`y0`, `y∞`) and saturation (`s0`, `s∞`) parameter pairs.
Plastic-strain evolution follows

```text
σ = σs + (σy - σs) exp(-β εp)
β = max(β0 - β1 ln(ε̇/ε̇0), 0)
```

The curve includes an elastic loading segment with the configured Young's
modulus, followed by the PTW flow-stress response. The generated `output/`
directory contains per-run CSV raw data, one SVG plot per run, an overlaid
`stress_strain_sweep.svg`, and a `manifest.json` describing the parameters.

## Tests

```sh
python -m unittest discover -s tests
```
