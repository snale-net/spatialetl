# SpatialETL

**A modular Python framework for geospatial and scientific data processing.**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/Python-%3E%3D3.12-blue.svg)](https://www.python.org/)
[![Documentation](https://img.shields.io/badge/Documentation-Read%20the%20Docs-blue)](https://spatialetl.readthedocs.io/)

SpatialETL is an open-source Python framework designed to extract, transform and load (ETL) geospatial and scientific datasets.

It provides a modular architecture to work with multidimensional gridded data and multipoint datasets, particularly in the context of oceanography, meteorology and environmental modelling.

Its extensible provider-based architecture makes it possible to integrate data from different formats, scientific models and data sources into a common processing framework.

## Key features

- **Multidimensional data processing** – Work with structured geospatial datasets, multidimensional grids and multipoint observations.
- **Modular architecture** – A dedicated core provides shared processing capabilities, while independent providers handle specific data sources and formats.
- **Scientific data integration** – Support for widely used scientific data formats and modelling systems.
- **Extensible providers** – Install only the integrations required by your projects.
- **High-performance scientific computing** – Built around the Python scientific computing ecosystem.
- **Open source** – Released under the MIT license.

## Architecture

SpatialETL is organized into three main components:

| Component | Purpose |
|---|---|
| `spatialetl-core` | Core data structures and processing capabilities. |
| `spatialetl-providers-*` | Integrations with data formats, scientific models and external data sources. |
| `spatialetl` | Main package providing a unified entry point and optional provider dependencies. |

This architecture separates data processing from data-source-specific implementations, making the framework easier to maintain and extend.

## Supported providers

SpatialETL provides optional integrations for several scientific data formats and modelling systems.

### Data formats and infrastructure

| Provider | Integration |
|---|---|
| GDAL | Geospatial data processing |
| NetCDF | Multidimensional scientific datasets |
| GRIB | Meteorological and scientific data |
| MPI | Parallel computing |
| InterpCGAL | Interpolation capabilities |

### Scientific models and data sources

| Provider | Integration |
|---|---|
| ECMWF | Meteorological data |
| GMT | Generic Mapping Tools |
| HYCOM | Hybrid Coordinate Ocean Model |
| Mercator | Oceanographic data |
| Météo-France | Meteorological data |
| SWAN | Wave modelling |
| SYMPHONIE | Ocean modelling |
| TELEMAC | Hydrodynamic modelling |
| WW3 | WaveWatch III |

Providers are distributed as optional dependencies, allowing users to select the integrations required by their applications.

## Installation

Install the base package:

```bash
pip install spatialetl
```

Install optional providers according to your requirements:

```bash
# GDAL support
pip install "spatialetl[gdal]"

# NetCDF support
pip install "spatialetl[netcdf]"

# GRIB support
pip install "spatialetl[grib]"

# ECMWF integration
pip install "spatialetl[ecmwf]"

# Multiple integrations
pip install "spatialetl[netcdf,gdal,grib]"
```

Install all available providers:

```bash
pip install "spatialetl[all]"
```

Some providers may require additional system libraries or external tools. Please refer to their respective documentation for installation requirements.

## Development

SpatialETL uses a modular workspace managed with [uv](https://docs.astral.sh/uv/).

Clone the repository:

```bash
git clone https://github.com/snale-net/spatialetl.git
cd spatialetl
```

Install the development environment:

```bash
uv sync --all-extras
```

Run the test suite:

```bash
uv run pytest
```

## Documentation

Full documentation, technical references and examples are available at:

**[https://spatialetl.readthedocs.io/](https://spatialetl.readthedocs.io/)**

## Contributing

Contributions are welcome!

You can contribute by:
- Reporting bugs and suggesting improvements.
- Implementing new data providers.
- Improving existing integrations.
- Adding examples and documentation.
- Submitting pull requests.

Please read [CONTRIBUTING.rst](CONTRIBUTING.rst) before submitting a contribution.

## License

SpatialETL is distributed under the MIT License.

See [LICENSE](LICENSE) for details.

## Maintainer

Developed and maintained by **SNALE**.

Website: https://lab.snale.net/produits/pyspatialetl

GitHub: https://github.com/snale-net/spatialetl