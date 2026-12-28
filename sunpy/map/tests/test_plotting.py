"""
Test Generic Map
"""
import copy

import matplotlib.colors as mcolor
import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.figure import Figure

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from astropy.wcs.wcsapi import SlicedLowLevelWCS

import sunpy
import sunpy.coordinates
import sunpy.map
from sunpy.coordinates import HeliographicStonyhurst
from sunpy.data.test import get_test_filepath
from sunpy.tests.helpers import figure_test, fix_map_wcs
from sunpy.util.exceptions import SunpyUserWarning

pytestmark = pytest.mark.filterwarnings('ignore:Missing metadata')


@pytest.fixture
def heliographic_test_map():
    m = sunpy.map.Map(get_test_filepath('heliographic_phase_map.fits.gz'))
    return fix_map_wcs(m)


@pytest.fixture
def aia171_test_map_with_mask(aia171_test_map):
    shape = aia171_test_map.data.shape
    mask = np.zeros_like(aia171_test_map.data, dtype=bool)
    mask[0:shape[0] // 2, 0:shape[1] // 2] = True
    return sunpy.map.Map(np.ma.array(
        aia171_test_map.data, mask=mask),
        aia171_test_map.meta)


@figure_test
def test_plot_aia171(aia171_test_map):
    aia171_test_map.plot()


@figure_test
def test_plot_rotated_aia171(aia171_test_map):
    # Check that plotting a rotated map and a rectangle works as expected

    # Set rotation metadata
    aia171_test_map.meta['CROTA2'] = 45
    # Plot map
    aia171_test_map.plot()
    # Plot rectangle
    bottom_left = SkyCoord(
        0 * u.arcsec, 0 * u.arcsec, frame=aia171_test_map.coordinate_frame)
    w = 100 * u.arcsec
    h = 200 * u.arcsec
    aia171_test_map.draw_quadrangle(bottom_left, width=w, height=h)


@figure_test
def test_plot_aia171_clip(aia171_test_map):
    aia171_test_map.plot(clip_interval=(5., 99.)*u.percent)


@figure_test
def test_peek_aia171(aia171_test_map):
    aia171_test_map.peek()


@figure_test
def test_peek_grid_aia171(aia171_test_map):
    aia171_test_map.peek(draw_grid=True)


@figure_test
def test_peek_grid_spacing_aia171(aia171_test_map):
    aia171_test_map.peek(draw_grid=(5, 5) * u.deg)


@figure_test
def test_peek_limb_aia171(aia171_test_map):
    aia171_test_map.peek(draw_limb=True)


@figure_test
def test_draw_grid_aia171(aia171_test_map):
    aia171_test_map.plot()
    aia171_test_map.draw_grid(grid_spacing=(30, 40) * u.deg)
    aia171_test_map.draw_grid(system='carrington', color='blue')


@figure_test
def test_peek_grid_limb_aia171(aia171_test_map):
    aia171_test_map.peek(draw_grid=True, draw_limb=True)


@figure_test
def test_rectangle_aia171_width_height(aia171_test_map):
    aia171_test_map.plot()
    bottom_left = SkyCoord(
        0 * u.arcsec, 0 * u.arcsec, frame=aia171_test_map.coordinate_frame)
    w = 100 * u.arcsec
    h = 100 * u.arcsec
    aia171_test_map.draw_quadrangle(bottom_left, width=w, height=h)


@figure_test
def test_rectangle_aia171_top_right(aia171_test_map):
    aia171_test_map.plot()
    bottom_left = SkyCoord(
        0 * u.arcsec, 0 * u.arcsec, frame=aia171_test_map.coordinate_frame)
    top_right = SkyCoord(
        100 * u.arcsec, 100 * u.arcsec, frame=aia171_test_map.coordinate_frame)
    aia171_test_map.draw_quadrangle(bottom_left, top_right=top_right, label='Rectangle')
    plt.legend()  # Check that the 'Rectangle' label shows up in the legend


@pytest.mark.parametrize("frame", ["map", "hgs"])
def test_quadrangle_anchor_pixel(aia171_test_map, frame):
    # The quadrangle must be drawn at the right place whatever the units of the WCS
    bottom_left = SkyCoord(100 * u.arcsec, 100 * u.arcsec, frame=aia171_test_map.coordinate_frame)
    if frame == "hgs":
        bottom_left = bottom_left.transform_to(HeliographicStonyhurst(obstime=aia171_test_map.date))
    ax = Figure().add_subplot(projection=aia171_test_map)
    quad = aia171_test_map.draw_quadrangle(bottom_left, width=10 * u.deg, height=10 * u.deg, axes=ax)

    anchor = quad.get_transform().transform(quad.get_path().vertices[:1])
    anchor = ax.transData.inverted().transform(anchor)[0]
    expected = aia171_test_map.wcs.world_to_pixel(bottom_left)
    np.testing.assert_allclose(anchor, expected, atol=1e-6)


@figure_test
def test_quadrangle_aia17_width_height(aia171_test_map):
    aia171_test_map.plot()
    bottom_left = SkyCoord(
        50 * u.deg, -10 * u.deg, frame=HeliographicStonyhurst, obstime=aia171_test_map.date)
    w = 30 * u.deg
    h = 90 * u.deg
    aia171_test_map.draw_quadrangle(bottom_left=bottom_left.frame, width=w, height=h)


@figure_test
def test_quadrangle_aia17_pix_width_height(aia171_test_map):
    aia171_test_map.plot()
    aia171_test_map.draw_quadrangle(bottom_left=(50, 50)*u.pix, width=30*u.pix,
                                    height=50*u.pix, edgecolor="cyan")


@figure_test
def test_quadrangle_aia17_top_right(aia171_test_map):
    aia171_test_map.plot()
    bottom_left = SkyCoord(
        50 * u.deg, -10 * u.deg, frame=HeliographicStonyhurst, obstime=aia171_test_map.date)
    top_right = SkyCoord(
        65 * u.deg, 50 * u.deg, frame=HeliographicStonyhurst, obstime=aia171_test_map.date)
    aia171_test_map.draw_quadrangle(bottom_left, top_right=top_right, label='Quadrangle')
    plt.legend()  # Check that the 'Quadrangle' label shows up in the legend


@figure_test
def test_quadrangle_aia17_pix_top_right(aia171_test_map):
    aia171_test_map.plot()
    aia171_test_map.draw_quadrangle(bottom_left=(50, 50)*u.pix,
                                    top_right=(80, 90)*u.pix, edgecolor='cyan')


@figure_test
def test_quadrangle_aia17_pix_top_right_different_axes(aia171_test_map):
    # Plot the map rotated by 30 degrees
    aia171_test_map.rotate(30*u.deg).plot()
    # Plot a rectangle in the pixel space of the original map
    aia171_test_map.draw_quadrangle(bottom_left=(50, 50)*u.pix,
                                    top_right=(80, 90)*u.pix, edgecolor='cyan')


@pytest.mark.parametrize("kwargs", [{"top_right": (80, 90) * u.pix},
                                    {"width": 30 * u.pix, "height": 40 * u.pix}])
def test_draw_quadrangle_pixel_extent(aia171_test_map, kwargs):
    # Pixel input is parsed by the same helper that submap uses, so checking it here
    # outside of a figure comparison.
    fig = Figure()
    ax = fig.add_subplot(projection=aia171_test_map)
    quad = aia171_test_map.draw_quadrangle(bottom_left=(50, 50)*u.pix, axes=ax, **kwargs)
    vertices = quad.get_xy()
    np.testing.assert_allclose(np.min(vertices, axis=0), [50, 50])
    np.testing.assert_allclose(np.max(vertices, axis=0), [80, 90])


@figure_test
def test_plot_masked_aia171(aia171_test_map_with_mask):
    aia171_test_map_with_mask.plot()


@figure_test
def test_plot_aia171_superpixel(aia171_test_map):
    aia171_test_map.superpixel((3, 2) * u.pix, offset=(4, 4) * u.pix).plot()


@figure_test
def test_plot_resample(carrington_map):
    # Test that super-pixelling a map preserves the coordinate system correctly.
    # The two plots should have identical coordinate grids
    resamp = carrington_map.resample([10, 5] * u.pix)

    plt.figure()
    ax1 = plt.subplot(121, projection=carrington_map)
    ax2 = plt.subplot(122, projection=resamp)

    carrington_map.plot(axes=ax1)
    resamp.plot(axes=ax2)

    for ax in [ax1, ax2]:
        ax.coords.grid(True, color='tab:red', ls='solid', lw=2, alpha=1)


@figure_test
def test_plot_superpixel(carrington_map):
    # Test that super-pixelling a map preserves the coordinate system correctly.
    # The two plots should have identical coordinate grids
    superpix = carrington_map.superpixel([2, 2] * u.pix)

    plt.figure()
    ax1 = plt.subplot(121, projection=carrington_map)
    ax2 = plt.subplot(122, projection=superpix)

    carrington_map.plot(axes=ax1)
    superpix.plot(axes=ax2)

    for ax in [ax1, ax2]:
        ax.coords.grid(True, color='tab:red', ls='solid', lw=2, alpha=1)


@figure_test
def test_plot_masked_aia171_superpixel(aia171_test_map_with_mask):
    aia171_test_map_with_mask.superpixel(
        (9, 7) * u.pix, offset=(4, 4) * u.pix).plot()


@figure_test
def test_plot_masked_aia171_superpixel_conservative_mask_true(aia171_test_map_with_mask):
    aia171_test_map_with_mask.superpixel((9, 7) * u.pix, offset=(4, 4) * u.pix, conservative_mask=True).plot()


@figure_test
def test_draw_contours_aia(aia171_test_map):
    aia171_test_map.plot()
    aia171_test_map.draw_contours(u.Quantity(np.arange(1, 100, 10), 'percent'))


@figure_test
def test_draw_contours_different_wcs(aia171_test_map):
    aia171_test_map._data = aia171_test_map.data.astype('float32')
    rotated_map = aia171_test_map.rotate(30*u.deg, order=3)
    rotated_map.plot()
    aia171_test_map.draw_contours(u.Quantity(np.arange(1, 100, 10), 'percent'))


@figure_test
def test_draw_contours_aia_fill(aia171_test_map):
    aia171_test_map.plot()
    aia171_test_map.draw_contours(u.Quantity(np.arange(1, 100, 10), 'percent'), fill=True)


@figure_test
def test_heliographic_peek(heliographic_test_map):
    heliographic_test_map.peek()


@figure_test
def test_heliographic_quadrangle_width_height(heliographic_test_map):
    heliographic_test_map.plot()
    bottom_left = SkyCoord(
        60 * u.deg, 50 * u.deg, frame=heliographic_test_map.coordinate_frame)
    w = 13 * u.deg
    h = 13 * u.deg
    heliographic_test_map.draw_quadrangle(bottom_left, width=w, height=h, edgecolor='cyan')


@figure_test
def test_heliographic_quadrangle_top_right(heliographic_test_map):
    heliographic_test_map.plot()
    bottom_left = SkyCoord(
        60 * u.deg, 50 * u.deg, frame=heliographic_test_map.coordinate_frame)
    top_right = SkyCoord(
        80 * u.deg, 90 * u.deg, frame=heliographic_test_map.coordinate_frame)
    heliographic_test_map.draw_quadrangle(bottom_left, top_right=top_right, edgecolor='cyan')


@figure_test
def test_heliographic_grid_annotations(heliographic_test_map):
    heliographic_test_map.plot()
    heliographic_test_map.draw_grid(annotate=False)


def test_plot_norm_error(aia171_test_map):
    # Check that duplicating vmin, vmax raises an error
    norm = mcolor.Normalize(vmin=0, vmax=1)
    with pytest.raises(ValueError, match='Cannot manually specify vmin'):
        aia171_test_map.plot(norm=norm, vmin=0)
    with pytest.raises(ValueError, match='Cannot manually specify vmax'):
        aia171_test_map.plot(norm=norm, vmax=0)


def test_quadrangle_no_wcsaxes(aia171_test_map):
    ax = Figure().add_subplot(projection=None)  # create a non-WCSAxes plot

    bottom_left = SkyCoord(
        [0, 1] * u.arcsec, [0, 1] * u.arcsec, frame=aia171_test_map.coordinate_frame)
    with pytest.raises(TypeError, match='WCSAxes'):
        aia171_test_map.draw_quadrangle(bottom_left, axes=ax)


def test_different_wcs_plot_warning(aia171_test_map, hmi_test_map):
    fig = Figure()
    ax = fig.add_subplot(projection=aia171_test_map)
    with pytest.warns(SunpyUserWarning,
                      match=(r'The map world coordinate system \(WCS\) is different '
                             'from the axes WCS')):
        hmi_test_map.plot(axes=ax, autoalign=False)


@figure_test
def test_draw_limb_different_observer(aia171_test_map):
    # Create a new map from the test map with a different observer location
    new_map = copy.deepcopy(aia171_test_map)
    del new_map.meta['haex_obs']
    del new_map.meta['haey_obs']
    del new_map.meta['haez_obs']
    new_map.meta['hgln_obs'] = 45
    new_map.meta['hglt_obs'] = 10

    aia171_test_map.plot()
    new_map.draw_limb(color='red')


@figure_test
def test_draw_limb_heliographic_stonyhurst(aia171_test_map):
    # Create the WCS header for HGS axes
    header = {
        'date-obs': aia171_test_map.date.utc.isot,
        'mjd-obs': 55607.000004,
        'naxis': 2,
        'naxis1': 360,
        'naxis2': 180,
        'ctype1': 'HGLN-CAR',
        'ctype2': 'HGLT-CAR',
        'cdelt1': 1,
        'cdelt2': 1,
        'cunit1': 'deg',
        'cunit2': 'deg',
        'crpix1': 180.5,
        'crpix2': 90.5,
        'crval1': 0,
        'crval2': 0,
        'lonpole': 0,
    }
    fig = Figure()
    ax = fig.add_subplot(projection=WCS(header))
    aia171_test_map.draw_limb(axes=ax, color='red')
    ax.set_xlim(0, 360)
    ax.set_ylim(0, 180)
    return fig


@figure_test
def test_map_draw_extent(aia171_test_map):
    cropped_test_map = aia171_test_map.submap([0, 58]*u.pixel,
                                              top_right=[80, 75]*u.pixel)
    fig = Figure()
    ax = fig.add_subplot(projection=aia171_test_map)
    aia171_test_map.plot(axes=ax)
    cropped_test_map.draw_extent(axes=ax, color="k")
    return fig


@figure_test
@pytest.mark.parametrize("autoalign", [True, 'mesh', 'image'])
def test_plot_autoalign(aia171_test_map, autoalign):
    aia171_test_map._data = aia171_test_map.data.astype('float32')
    rotated_map = aia171_test_map.rotate(30*u.deg, order=3)

    # Plotting the rotated map on the original projection should appear de-rotated
    fig = Figure()
    ax = fig.add_subplot(projection=aia171_test_map)
    ret = rotated_map.plot(axes=ax, autoalign=autoalign)
    assert ret.zorder == 0
    return fig


def test_plot_autoalign_bad_inputs(aia171_test_map):
    with pytest.raises(ValueError, match=r"The value for `autoalign` must be one of \[False, True, 'mesh', 'image'\]."):
        aia171_test_map.plot(autoalign='bad')


@figure_test
def test_plot_autoalign_datalim(adjusted_test_maps):
    # Test whether the plot limits are expanded by the overplotted map
    aia171_test_map = adjusted_test_maps[0].submap([20, 20]*u.pixel, top_right=[100, 80]*u.pixel)
    hmi_test_map = adjusted_test_maps[1].submap([0, 0]*u.pixel, top_right=[120, 80]*u.pixel)
    hmi_test_map.meta['crota2'] = 150

    fig = Figure()
    ax = fig.add_subplot(projection=aia171_test_map)
    aia171_test_map.plot(axes=ax)
    hmi_test_map.plot(axes=ax, autoalign=True, alpha=0.75)
    return fig


@figure_test
def test_plot_autoalign_pixel_alignment(aia171_test_map):
    # Verify that autoalign=True does not affect pixel alignment
    x, y = (z.value for z in aia171_test_map.reference_pixel)

    fig = Figure(figsize=(15, 4))

    ax1 = fig.add_subplot(131, projection=aia171_test_map)
    aia171_test_map.plot(axes=ax1, autoalign=False, title='autoalign=False')
    ax1.grid(False)
    ax1.set_xlim(x - 2, x + 2)
    ax1.set_ylim(y - 2, y + 2)

    ax2 = fig.add_subplot(132, projection=aia171_test_map)
    aia171_test_map.plot(axes=ax2, autoalign="mesh", title='autoalign=mesh')
    ax2.grid(False)
    ax2.set_xlim(x - 2, x + 2)
    ax2.set_ylim(y - 2, y + 2)

    ax3 = fig.add_subplot(133, projection=aia171_test_map)
    aia171_test_map.plot(axes=ax3, autoalign="image", title='autoalign=image')
    ax3.grid(False)
    ax3.set_xlim(x - 2, x + 2)
    ax3.set_ylim(y - 2, y + 2)

    return fig


@figure_test
def test_plot_autoalign_image_incomplete(aia171_test_map):
    aia = aia171_test_map.submap([40, 30]*u.pix, top_right=[90, 100]*u.pix)
    wcs = WCS({
        'cdelt1': 100,
        'cdelt2': 100,
        'cunit1': 'arcsec',
        'cunit2': 'arcsec',
        'ctype1': 'HPLN-TAN',
        'ctype2': 'HPLT-TAN',
        'hgln_obs': -10,
        'hglt_obs': 20,
        'dsun_obs': aia.dsun.value,
        'rsun_ref': aia.rsun_meters.value,
        'date-obs': aia.date.isot,
        'mjd-obs': aia.date.mjd,
    })

    fig = Figure(figsize=(15, 4))

    ax1 = fig.add_subplot(131, projection=wcs)
    aia.plot(axes=ax1, autoalign=True, title='autoalign=True')
    aia.draw_extent(axes=ax1, color='red')

    ax2 = fig.add_subplot(132, projection=wcs)
    aia.plot(axes=ax2, autoalign="mesh", title='autoalign=mesh')
    aia.draw_extent(axes=ax2, color='red')

    ax3 = fig.add_subplot(133, projection=wcs)
    with pytest.warns(match="Cannot draw all of the autoaligned image"):
        aia.plot(axes=ax3, autoalign="image", title='autoalign=image')
    aia.draw_extent(axes=ax3, color='red')

    return fig


def test_plot_autoalign_image_fail(aia171_test_map):
    aia = aia171_test_map.submap([0, 30]*u.pix, top_right=[90, 100]*u.pix)
    wcs = WCS({
        'cdelt1': 100,
        'cdelt2': 100,
        'cunit1': 'arcsec',
        'cunit2': 'arcsec',
        'ctype1': 'HPLN-TAN',
        'ctype2': 'HPLT-TAN',
        'hgln_obs': -10,
        'hglt_obs': 20,
        'dsun_obs': aia.dsun.value,
        'rsun_ref': aia.rsun_meters.value,
        'date-obs': aia.date.isot,
        'mjd-obs': aia.date.mjd,
    })

    fig = Figure()
    ax = fig.add_subplot(projection=wcs)
    with pytest.raises(RuntimeError, match="Cannot draw an autoaligned image at all"):
        aia.plot(axes=ax, autoalign='image')


def test_plot_uint8(aia171_test_map):
    # Check that plotting a map with uint8 data does not raise an error
    aia171_uint8 = sunpy.map.Map(aia171_test_map.data.astype('uint8'), aia171_test_map.meta)
    fig = Figure()
    ax = fig.add_subplot(projection=aia171_uint8)
    aia171_uint8.plot(axes=ax)


def test_degree_map_wcs_resample(carrington_map):
    # A preserve_units WCS in degrees segfaults when its cdelt is set after
    # set() (astropy#20417), which is what rebinning does to the map WCS
    rebinned = carrington_map.rebin((2, 2))
    assert u.allclose(rebinned.scale[0], 2 * carrington_map.scale[0])


@pytest.mark.parametrize(("method", "kwargs"), [
    ("draw_grid", {"grid_spacing": (5, 5) * u.deg}),
    ("draw_limb", {}),
    ("draw_extent", {}),
    ("draw_quadrangle", {
        "bottom_left": (50, 50) * u.pix,
        "width": 30 * u.pix,
        "height": 50 * u.pix,
    }),
    ("draw_contours", {"levels": np.arange(1, 100, 10) * u.percent}),
])
def test_auto_format_plot_methods(aia171_test_map, method, kwargs):
    # Unformatted axes receive standard title and axis labels
    fig = Figure()
    ax = fig.add_subplot(projection=aia171_test_map)
    getattr(aia171_test_map, method)(axes=ax, **kwargs)
    assert ax.get_title() == aia171_test_map.latex_name
    assert ax.coords[0].get_axislabel() == "Helioprojective Longitude (Solar-X)"
    assert ax.coords[1].get_axislabel() == "Helioprojective Latitude (Solar-Y)"

    # Existing custom title and axis labels are preserved
    fig_custom = Figure()
    ax_custom = fig_custom.add_subplot(projection=aia171_test_map)
    ax_custom.set_title("Custom Title")
    ax_custom.coords[0].set_axislabel("Custom X")
    ax_custom.coords[1].set_axislabel("Custom Y")
    getattr(aia171_test_map, method)(axes=ax_custom, **kwargs)
    assert ax_custom.get_title() == "Custom Title"
    assert ax_custom.coords[0].get_axislabel() == "Custom X"
    assert ax_custom.coords[1].get_axislabel() == "Custom Y"


def test_plot_preserves_and_overrides_formatting(aia171_test_map, hmi_test_map):
    # Overlay plot() preserves non-default title and axis labels
    fig = Figure()
    ax = fig.add_subplot(projection=aia171_test_map)
    aia171_test_map.plot(axes=ax, title="Base Map Title")
    ax.coords[0].set_axislabel("Custom X")
    hmi_test_map.plot(axes=ax)
    assert ax.get_title() == "Base Map Title"
    assert ax.coords[0].get_axislabel() == "Custom X"

    # Explicit title=False clears title while setting axis labels
    fig_no_title = Figure()
    ax_no_title = fig_no_title.add_subplot(projection=aia171_test_map)
    aia171_test_map.plot(axes=ax_no_title, title=False)
    assert ax_no_title.get_title() == ""
    assert ax_no_title.coords[0].get_axislabel() == "Helioprojective Longitude (Solar-X)"

    # annotate=False skips formatting
    fig_no_annot = Figure()
    ax_no_annot = fig_no_annot.add_subplot(projection=aia171_test_map)
    aia171_test_map.plot(axes=ax_no_annot, annotate=False)
    assert ax_no_annot.get_title() == ""
    assert ax_no_annot.coords[0].get_axislabel() == "custom:pos.helioprojective.lon"

    # Title from plot_settings is used for draw_contours without leaking into contour kwargs
    smap_with_title = copy.deepcopy(aia171_test_map)
    smap_with_title.plot_settings["title"] = "Settings Title"
    fig_settings = Figure()
    ax_settings = fig_settings.add_subplot(projection=smap_with_title)
    smap_with_title.draw_contours([10, 50] * u.percent, axes=ax_settings)
    assert ax_settings.get_title() == "Settings Title"

    # Falsy plot_settings["title"] does not set literal "False"
    smap_false_title = copy.deepcopy(aia171_test_map)
    smap_false_title.plot_settings["title"] = False
    fig_false = Figure()
    ax_false = fig_false.add_subplot(projection=smap_false_title)
    smap_false_title.plot(axes=ax_false)
    assert ax_false.get_title() == ""


def test_auto_format_respects_suppressed_plot_and_edge_cases(aia171_test_map):
    # plot(title=False) followed by draw_* does not re-add the default title
    fig = Figure()
    ax = fig.add_subplot(projection=aia171_test_map)
    aia171_test_map.plot(axes=ax, title=False)
    aia171_test_map.draw_grid(axes=ax)
    aia171_test_map.draw_limb(axes=ax)
    assert ax.get_title() == ""
    assert ax.coords[0].get_axislabel() == "Helioprojective Longitude (Solar-X)"

    # plot(annotate=False) followed by draw_* keeps the axes unannotated
    fig_no_annot = Figure()
    ax_no_annot = fig_no_annot.add_subplot(projection=aia171_test_map)
    aia171_test_map.plot(axes=ax_no_annot, annotate=False)
    aia171_test_map.draw_grid(axes=ax_no_annot)
    aia171_test_map.draw_quadrangle(
        (50, 50) * u.pix, width=30 * u.pix, height=50 * u.pix, axes=ax_no_annot
    )
    assert ax_no_annot.get_title() == ""
    assert ax_no_annot.coords[0].get_axislabel() == "custom:pos.helioprojective.lon"

    # Clearing the axes resets the auto-format state
    ax_no_annot.clear()
    aia171_test_map.draw_contours([10, 50] * u.percent, axes=ax_no_annot)
    assert ax_no_annot.get_title() == aia171_test_map.latex_name
    assert ax_no_annot.coords[0].get_axislabel() == "Helioprojective Longitude (Solar-X)"

    # Non-center custom titles are preserved without adding a center title
    fig_left = Figure()
    ax_left = fig_left.add_subplot(projection=aia171_test_map)
    ax_left.set_title("Left Title", loc="left")
    aia171_test_map.draw_limb(axes=ax_left)
    assert ax_left.get_title(loc="left") == "Left Title"
    assert ax_left.get_title(loc="center") == ""

    # APE-14 WCSAxes without .wcs attribute still work with draw_*
    sliced_wcs = SlicedLowLevelWCS(aia171_test_map.wcs, (slice(None), slice(None)))
    fig_sliced = Figure()
    ax_sliced = fig_sliced.add_subplot(projection=sliced_wcs)
    aia171_test_map.draw_limb(axes=ax_sliced)
    assert ax_sliced.get_title() == aia171_test_map.latex_name
