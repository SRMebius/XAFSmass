# XAFSmass

XAFSmass is a desktop application for planning solid X-ray absorption spectroscopy samples. It estimates compound and diluent masses, sample thickness, element mass fraction, edge step, and before/after-edge transmission, and plots elemental mass attenuation coefficients.

## Requirements

- Python 3.9 or later
- Packages listed in `requirements.txt`
- Elemental XCOM tables for the elements used in a calculation

## Install and run

```bash
python -m pip install -r requirements.txt
python XAFSmass.py
```

## XCOM data files

The XCOM tables are not included in this repository. Obtain the required elemental tables from the [NIST XCOM Photon Cross Sections Database](https://www.nist.gov/pml/xcom-photon-cross-sections-database) and place them in the `XCOMmuDB` directory. The application accepts `.XCOM` and `.xcom` file extensions and expects filenames based on element symbols, such as `Fe.xcom`.

NIST Standard Reference Data have separate terms and conditions. Review the [NIST SRD copyright, fair-use, and licensing terms](https://www.nist.gov/open/copyright-fair-use-and-licensing-statements-srd-data-and-software) before copying or redistributing XCOM tables. The XCOM database is separate from this application's MIT license.

## License

The XAFSmass application code and included interface/icon assets are released under the MIT License. See `LICENSE`.
