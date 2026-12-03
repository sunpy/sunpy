from matplotlib.figure import Figure

import astropy.units as u
from astropy.wcs import WCS

from sunpy.tests.helpers import figure_test
from sunpy.visualization import axis_labels_from_wcs, show_hpr_impact_angle


@figure_test
def test_show_hpr_impact_angle():
    wcs = WCS({
        'ctype1': 'HRLN-CAR',
        'ctype2': 'HRLT-CAR',
        'cdelt1': 1,
        'cdelt2': 1,
        'crpix1': 180.5,
        'crpix2': 90.5,
        'crval1': 180,
        'crval2': 0,
    })

    fig = Figure(figsize=(9, 4))
    ax1 = fig.add_subplot(121, projection=wcs)
    ax1.grid()

    ax1.set_xlim(-0.5, 360 - 0.5)
    ax1.set_ylim(-0.5, 180 - 0.5)
    ax1.coords[0].set_ticks(spacing=90*u.deg)
    ax1.coords[1].set_ticks(spacing=30*u.deg)
    ax1.set_aspect(2)

    ax1.set_title("Shows declination by default")

    ax2 = fig.add_subplot(122, projection=wcs)
    ax2.grid()

    show_hpr_impact_angle(ax2.coords[1])

    ax2.set_xlim(-0.5, 360 - 0.5)
    ax2.set_ylim(-0.5, 180 - 0.5)
    ax2.coords[0].set_ticks(spacing=90*u.deg)
    ax2.coords[1].set_ticks(spacing=30*u.deg)
    ax2.set_aspect(2)

    ax2.set_title("Changed to show impact angle")

    return fig


def test_axis_labels_from_wcs():
    wcs = WCS({
        'ctype1': 'HPLN-TAN',
        'ctype2': 'HPLT-TAN',
        'cdelt1': 1,
        'cdelt2': 1,
        'cunit1': 'arcsec',
        'cunit2': 'arcsec',
        'crpix1': 5,
        'crpix2': 5,
        'crval1': 0,
        'crval2': 0,
    })
    assert axis_labels_from_wcs(wcs) == ['Helioprojective Longitude (Solar-X)',
                                         'Helioprojective Latitude (Solar-Y)']


def test_axis_labels_from_wcs_unknown_physical_type():
    wcs = WCS({
        'ctype1': 'RA---TAN',
        'ctype2': 'DEC--TAN',
        'cdelt1': 1,
        'cdelt2': 1,
        'cunit1': 'deg',
        'cunit2': 'deg',
        'crpix1': 5,
        'crpix2': 5,
        'crval1': 0,
        'crval2': 0,
    })
    # There are no SunPy-specific labels for these physical types
    assert axis_labels_from_wcs(wcs) == [None, None]
