# SoilHydro Documentation

This directory contains the complete ReadTheDocs documentation for the SoilHydro package.

## Building the Documentation Locally

### Prerequisites

Install the documentation requirements:

```bash
pip install -r requirements.txt
```

### Build HTML Documentation

```bash
cd docs
make html
```

The built documentation will be in `build/html/`. Open `build/html/index.html` in your browser.

### Build PDF Documentation

```bash
make latexpdf
```

The PDF will be in `build/latex/SoilHydro.pdf`.

### Clean Build Files

```bash
make clean
```

## Documentation Structure

```
docs/
├── source/
│   ├── conf.py                 # Sphinx configuration
│   ├── index.rst               # Main landing page
│   ├── installation.rst        # Installation guide
│   ├── quickstart.rst          # Quick start tutorial
│   ├── references.bib          # Bibliography (BibTeX)
│   ├── bibliography.rst        # Bibliography page
│   │
│   ├── theory/                 # Scientific background
│   │   ├── overview.rst
│   │   ├── van_genuchten.rst
│   │   ├── kosugi.rst
│   │   ├── pdi_models.rst
│   │   ├── bimodal_models.rst
│   │   └── temperature_effects.rst
│   │
│   ├── user_guide/             # Usage guides
│   │   └── index.rst
│   │
│   ├── api/                    # API reference
│   │   ├── conversions.rst
│   │   ├── parameters.rst
│   │   ├── fitting.rst
│   │   └── physical_properties.rst
│   │
│   └── examples/               # Examples
│       └── index.rst
│
├── requirements.txt            # Doc build dependencies
├── Makefile                    # Build commands
└── README.md                   # This file
```

## Key Features

### Scientific Background

Comprehensive theoretical documentation including:

- **Van Genuchten-Mualem model**: Classical soil hydraulics
- **Kosugi model**: Lognormal pore size distribution
- **PDI models**: Complete moisture range with film flow
- **Bimodal models**: Dual-porosity for structured soils
- **Temperature effects**: Physical property corrections

### Proper Citations

All models and methods are properly cited using BibTeX:

- Van Genuchten (1980), Mualem (1976)
- Peters (2013, 2021, 2023) for PDI framework
- Durner (1994) for bimodal models
- Carsel & Parrish (1988) for parameter database
- And many more foundational papers

### API Documentation

Auto-generated API reference using Sphinx autodoc:

- All public functions documented
- Type hints and parameters
- Examples for each function
- Cross-references between docs

### Examples and Tutorials

Practical examples demonstrating:

- Basic conversions
- Parameter fitting
- PDI component analysis
- Bimodal soil modeling
- Temperature effects

## ReadTheDocs Integration

This documentation is configured for ReadTheDocs hosting via `.readthedocs.yaml`.

### Building on ReadTheDocs

The documentation will automatically build on ReadTheDocs when:

1. Repository is connected to ReadTheDocs
2. Commits are pushed to the repository
3. Configuration is read from `.readthedocs.yaml`

### Required Extensions

The following Sphinx extensions are used:

- `sphinx.ext.autodoc`: Auto-generate API docs from docstrings
- `sphinx.ext.napoleon`: Support NumPy/Google style docstrings
- `sphinx.ext.mathjax`: Render mathematical equations
- `sphinxcontrib.bibtex`: Bibliography support
- `myst_parser`: Markdown support

## Contributing to Documentation

### Adding New Pages

1. Create `.rst` file in appropriate directory
2. Add to relevant `index.rst` table of contents
3. Build and check output

### Adding Citations

1. Add entry to `source/references.bib` in BibTeX format
2. Cite in text using `:cite:p:` or `:cite:t:` roles
3. Bibliography auto-generates from cited works

### Mathematical Equations

Use LaTeX math syntax:

```rst
.. math::

   \theta(\psi) = \theta_r + \frac{\theta_s - \theta_r}{[1 + (\alpha |\psi|)^n]^m}
```

### Code Examples

Use code-block directive:

```rst
.. code-block:: python

   import soilhydro as sh
   psi = sh.theta_to_psi(0.25, model='vg', soil='loam')
```

## Documentation Standards

- **Theory pages**: Include equations, parameters, citations
- **API pages**: Auto-generated with examples
- **User guides**: Step-by-step tutorials
- **Examples**: Complete working code

## Troubleshooting

### Build Errors

If you encounter build errors:

1. Check that all requirements are installed
2. Verify Python version (3.8+)
3. Run `make clean` before rebuilding
4. Check Sphinx output for specific errors

### Missing Citations

If bibliography doesn't show:

1. Ensure `references.bib` is valid BibTeX
2. Check that entries are cited in text
3. Bibliography only shows cited works

### Import Errors in autodoc

If autodoc can't import modules:

1. Ensure soilhydro is installed: `pip install -e ..`
2. Check `sys.path` in `conf.py`
3. Verify module imports work in Python

## Version History

- **v1.0.0**: Initial comprehensive documentation with full scientific background

## Contact

For documentation issues, please open an issue on GitHub.
