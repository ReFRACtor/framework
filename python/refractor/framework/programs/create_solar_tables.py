'''The program create_solar_tables: write the solar absorption and continuum of
some bands to an HDF5 file that SolarAbsorptionTable and SolarContinuumTable
read. It is how a file like l2_solar_model.h5 is made for an instrument's bands:

  create_solar_tables --band 12950 13190 --band 6166 6286 -o solar_model.h5

Band number i (from 1) is in the groups Solar/Absorption/Absorption_<i> and
Solar/Continuum/Continuum_<i>.
'''
import argparse
import logging

import netCDF4
import numpy as np
import refractor.framework as rf
from refractor.framework.input import paths

logger = logging.getLogger(__name__)

# Exact in the SI, m s^-1 and J s
speed_of_light = 299792458.0
planck = 6.62607015e-34

continuum_unit = "ph / s / m^2 / micron"


def band_grid(band, padding, spacing):
    '''Wavenumbers from padding below the band to padding above it, cm^-1'''
    low, high = min(band) - padding, max(band) + padding
    if low <= 0:
        raise ValueError(f"The band {band} with a padding of {padding} cm^-1 goes down to {low} cm^-1")
    return low + spacing * np.arange(int(np.ceil((high - low) / spacing - 1e-6)) + 1)


def absorption(grid, line_list_filename):
    '''Transmission of the sun's lines, over the whole disk'''
    line_list = rf.SolarAbsorptionGfitFile(line_list_filename, 1.0)
    return line_list.solar_absorption_spectrum(rf.SpectralDomain(grid)).value


def continuum_solspec(grid, solspec_filename):
    '''A cubic fit of the measured spectrum, at every tenth of its points.

    The file has the wavelength in nm and the irradiance in W / m^2 / micron.
    The measurement has the sun's lines in it, so the fit is 1 to 3% below
    the continuum of l2_solar_model.h5.
    '''
    wavelength, irradiance = np.loadtxt(solspec_filename, unpack=True)
    photon_energy = planck * speed_of_light / (wavelength * 1e-9)
    # From long to short wavelength, so that the wavenumbers increase
    wavenumber = (1e7 / wavelength)[::-1]
    photons = (irradiance / photon_energy)[::-1]
    used = (wavenumber >= grid[0]) & (wavenumber <= grid[-1])
    if np.count_nonzero(used) < 20:
        raise ValueError(f"{solspec_filename} has {np.count_nonzero(used)} points from {grid[0]:g} to "
                         f"{grid[-1]:g} cm^-1, not enough for the fit")
    fit = np.polynomial.Polynomial.fit(wavenumber[used], photons[used], 3)
    # The last point too, so that the table covers the measured range
    table = np.unique(np.append(wavenumber[used][::10], wavenumber[used][-1]))
    return table, fit(table)


def continuum_param(grid, param_filename):
    '''The polynomial of a file of coefficients (solar_continuum_params.h5)'''
    coefficients = rf.HdfFile(param_filename).read_double_with_unit_1d("continuum_coeffs")
    polynomial = rf.SolarContinuumPolynomial(coefficients, False)
    table = np.linspace(grid[0], grid[-1], max(2, int(np.ceil((grid[-1] - grid[0]) / 10)) + 1))
    spectrum = polynomial.solar_continuum_spectrum(rf.SpectralDomain(table)).spectral_range
    return table, spectrum.convert(rf.Unit(continuum_unit)).data


def write_table(output, group, wavenumber, spectrum, unit):
    '''One table, as SolarAbsorptionTable and SolarContinuumTable read it'''
    g = output.createGroup(group)
    g.createDimension("n", len(wavenumber))
    for name, data, data_unit in (("wavenumber", wavenumber, "cm^-1"), ("spectrum", spectrum, unit)):
        v = g.createVariable(name, "f8", ("n",))
        v[:] = data
        v.Units = data_unit
    g["wavenumber"].Frame = "Solar rest frame"


def create_solar_tables(output_filename, bands, padding=150.0, spacing=0.001, continuum="solspec",
                        with_absorption=True, line_list_filename=None, continuum_filename=None):
    '''Write the tables of the bands, a list of pairs of wavenumbers in cm^-1.

    padding and spacing are in cm^-1; continuum is "solspec", "param" or None
    for no continuum. The file names are those installed with framework if
    they are None.
    '''
    if spacing <= 0 or padding < 0:
        raise ValueError(f"The spacing ({spacing}) must be positive and the padding ({padding}) not negative")
    methods = {"solspec": (continuum_solspec, paths.solar_solspec_filename),
               "param": (continuum_param, paths.solar_continuum_param_filename)}
    if continuum is not None and continuum not in methods:
        raise ValueError(f"Unknown continuum {continuum!r}, not one of {', '.join(methods)}")
    line_list_filename = line_list_filename or paths.solar_line_list_filename
    # Everything is calculated before the file is made
    tables = []
    for i, band in enumerate(bands, 1):
        grid = band_grid(band, padding, spacing)
        logger.info("Band %d: %g to %g cm^-1", i, grid[0], grid[-1])
        if with_absorption:
            tables.append((f"Solar/Absorption/Absorption_{i}", grid, absorption(grid, line_list_filename),
                           "dimensionless"))
        if continuum is not None:
            method, filename = methods[continuum]
            tables.append((f"Solar/Continuum/Continuum_{i}", *method(grid, continuum_filename or filename),
                           continuum_unit))
    with netCDF4.Dataset(output_filename, "w") as output:
        for table in tables:
            write_table(output, *table)


def main(args=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--band", nargs=2, type=float, action="append", required=True, metavar=("FROM", "TO"),
                        help="range of a band in the unit of --unit, once for each band")
    parser.add_argument("--unit", default="cm^-1", help="unit of --band, a wavenumber or a wavelength (cm^-1)")
    parser.add_argument("--padding", type=float, default=150.0, metavar="CM-1",
                        help="added to both ends of each band, cm^-1 (%(default)s)")
    parser.add_argument("--spacing", type=float, default=0.001, metavar="CM-1",
                        help="spacing of the absorption table, cm^-1 (%(default)s)")
    parser.add_argument("--continuum", choices=["solspec", "param", "none"], default="solspec",
                        help="a fit of the SOLSPEC measurement, a polynomial with given coefficients, or no continuum"
                        " (%(default)s)")
    parser.add_argument("--no-absorption", action="store_true", help="leave out the absorption")
    parser.add_argument("--line-list", metavar="FILE", help="GFIT solar line list (the installed solar_merged.108)")
    parser.add_argument("--continuum-file", metavar="FILE", help="input of the --continuum method (the installed one)")
    parser.add_argument("--output", "-o", metavar="FILE", default="solar_model.h5",
                        help="file to write (%(default)s)")
    arg = parser.parse_args(args)
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    bands = [[rf.DoubleWithUnit(v, arg.unit).convert_wave("cm^-1").value for v in band] for band in arg.band]
    try:
        create_solar_tables(arg.output, bands, arg.padding, arg.spacing,
                            None if arg.continuum == "none" else arg.continuum, not arg.no_absorption,
                            arg.line_list, arg.continuum_file)
    except ValueError as e:
        parser.error(str(e))


__all__ = [
    "create_solar_tables",
    "main",
]


if __name__ == "__main__":
    main()
