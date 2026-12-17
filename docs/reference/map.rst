.. _map:

Maps (`sunpy.map`)
******************

.. module:: sunpy.map

Maps are created with `sunpy.map.Map`, which accepts files, URLs, ``(data, header)`` pairs and other inputs.
It returns a `~sunpy.map.GenericMap`, or a subclass for the instrument that took the data (see :ref:`map-sources`).
All the methods and attributes of a map are documented in `~sunpy.map.GenericMap`.

Pixel, array and world coordinates
==================================

Maps use three coordinate conventions array, pixel and world see :ref:`ndcube's guide<ndcube:axes_definitions>` for more information.

The :meth:`map.wcs.pixel_to_world <astropy.wcs.WCS.pixel_to_world>` takes unitless pixel coordinates in **pixel order** ``(x, y)`` (column, row).
:meth:`map.wcs.world_to_pixel <astropy.wcs.WCS.world_to_pixel>` returns unitless coordinates in the same order.
Use pixel quantities (``u.pix``) in this order for pixel corners in :meth:`~sunpy.map.GenericMap.submap`, dimensions and offset in :meth:`~sunpy.map.GenericMap.resample` and :meth:`~sunpy.map.GenericMap.superpixel`.


Slicing and :meth:`~sunpy.map.GenericMap.rebin` follow the `~ndcube.NDCube` convention of **array order** ``(y, x)`` (row, column).
Map slicing takes unitless integer slice bounds in array order, e.g. ``map[2:4, 1:5]`` and integers or pixel quantities for the bin shape in :meth:`~sunpy.map.GenericMap.rebin`.
The :attr:`map.shape <sunpy.map.GenericMap.shape>` attribute gives the number of rows and columns in that order and :meth:`map.wcs.array_index_to_world <astropy.wcs.WCS.array_index_to_world>` take unitless integer indices in array order.
For example, ``map.wcs.array_index_to_world(2, 4)`` and ``map.wcs.pixel_to_world(4, 2)`` both give the world coordinate of the center of ``map.data[2, 4]``.

Similarly, ``map.submap([1, 2] * u.pix, top_right=[4, 3] * u.pix)`` selects the same pixels as ``map[2:4, 1:5]``.
The pixel coordinates include both corners, while the slice stops before row 4 and column 5.
Both maps have shape ``(2, 4)`` (two rows and four columns).

Finally, :meth:`~sunpy.map.GenericMap.crop` takes world coordinates as high-level objects such as `~astropy.coordinates.SkyCoord` and `~astropy.time.Time`,
and :meth:`~sunpy.map.GenericMap.crop_by_values` takes quantities in world axis order.

.. _map-operations:

Masks, uncertainties and views
==============================

What a `~sunpy.map.GenericMap` method does with the mask, uncertainty and metadata depends on what it does to the pixels.
Methods that select pixels keep the mask and uncertainty, arithmetic propagates them, methods that combine pixels combine the mask, and methods that interpolate drop both.

In the "Data" column, "view" means the result shares its data array with the original map, so changing one changes the other.
Use `copy.deepcopy` to get an independent map.
Where the mask and uncertainty are kept, they are views or copies in the same way as the data, except where noted.

.. list-table::
   :header-rows: 1
   :widths: 30 12 16 22 20

   * - Method
     - Data
     - Mask
     - Uncertainty
     - Metadata
   * - Slicing, ``map[rows, columns]``
     - view
     - kept
     - kept
     - updated
   * - :meth:`~ndcube.NDCube.crop`, :meth:`~ndcube.NDCube.crop_by_values`
     - view
     - kept
     - kept
     - updated
   * - :meth:`~sunpy.map.GenericMap.submap`
     - copy [#copy]_
     - kept
     - kept
     - updated
   * - :meth:`~sunpy.map.GenericMap.rebin`
     - new
     - combined [#bin]_
     - dropped [#rebin]_
     - updated
   * - :meth:`~sunpy.map.GenericMap.superpixel`
     - new
     - combined [#bin]_
     - dropped
     - updated
   * - :meth:`~sunpy.map.GenericMap.resample`
     - new
     - dropped
     - dropped
     - updated
   * - :meth:`~sunpy.map.GenericMap.rotate`
     - new
     - dropped
     - dropped
     - updated
   * - :func:`~sunpy.physics.differential_rotation.differential_rotate`
     - new
     - dropped
     - dropped
     - updated
   * - :meth:`~sunpy.map.GenericMap.reproject_to`
     - new
     - dropped
     - dropped
     - replaced [#reproject]_
   * - :meth:`~sunpy.map.GenericMap.shift_reference_coord`
     - view
     - copied
     - copied
     - updated
   * - ``+ - * /`` with a number, array or `~astropy.units.Quantity`
     - new
     - kept
     - propagated [#uncorrelated]_
     - updated
   * - ``**``
     - new
     - kept
     - dropped
     - updated
   * - :meth:`~ndcube.NDCube.to`
     - new
     - kept
     - converted
     - updated
   * - :meth:`~ndcube.NDCube.fill_masked`
     - new [#fill]_
     - kept [#fill]_
     - kept [#fill]_
     - kept
   * - `copy.deepcopy`
     - copy
     - copied
     - copied
     - copied

"Updated" means the other metadata is kept and the WCS keywords or the unit are changed to match the new data.
Every method returns a map of the same class as the original, with the same plot settings, except :meth:`~sunpy.map.GenericMap.reproject_to`, which returns a `~sunpy.map.GenericMap`.

.. [#copy] A view when ``copy=False``.
.. [#bin] A bin is masked only if all its pixels are masked, or if any are masked with ``conservative_mask=True`` (:meth:`~sunpy.map.GenericMap.superpixel`) or ``handle_mask=np.any`` (:meth:`~sunpy.map.GenericMap.rebin`).
   Masked pixels are left out when combining each bin, so a bin with some masked pixels is calculated from the rest; a sum over fewer pixels is smaller than its neighbours.
   A bin whose pixels are all masked has a data value of zero.
.. [#rebin] Propagated when ``propagate_uncertainties=True``.
.. [#uncorrelated] Uncertainties are assumed to be uncorrelated, so adding or subtracting two values that each have an uncertainty of σ gives √2 σ.
   Adding or subtracting a number or `~astropy.units.Quantity`, which has no uncertainty, leaves the uncertainty unchanged.
.. [#reproject] The metadata comes only from the target WCS, so all other keywords, including the unit, are lost.
.. [#fill] Changes this map instead when ``fill_in_place=True``.
   ``unmask=True`` unmasks the filled pixels, and ``uncertainty_fill_value`` fills their uncertainty.

Arithmetic between two maps is not supported, because sunpy cannot assume that two maps cover the same pixels on the Sun.
If you know they do, combine one map with the data of the other using :meth:`~ndcube.NDCube.to_nddata`, which keeps the masks and propagates the uncertainties of both, for example ``map1 - map2.to_nddata(wcs=None)``.

The mask and uncertainty are not stored in a map's metadata, so ``sunpy.map.Map(map.data, map.meta)``, or saving a map and loading it again, gives a map without them.

.. _map-classes:

.. currentmodule:: sunpy.map

sunpy.map Package
=================

.. automodapi:: sunpy.map
    :no-main-docstr:
    :inherited-members:
    :include-all-objects:
    :skip: make_fitswcs_header
    :skip: get_observer_meta
    :skip: make_heliographic_header

Header helpers
==============

The header_helper sub-module contains helper functions for generating FITS-WCS headers from Python objects.

.. automodapi:: sunpy.map.header_helper
    :no-main-docstr:
    :inherited-members:
    :include-all-objects:

.. _map-factory:

Map factory
===========

`sunpy.map.Map` is an instance of `~sunpy.map.map_factory.MapFactory`.

.. automodapi:: sunpy.map.map_factory
    :no-main-docstr:
    :no-inheritance-diagram:
    :skip: Map

.. _map-sources:

Instrument Map Classes
======================
Defined in ``sunpy.map.sources`` are a set of `~sunpy.map.GenericMap` subclasses which convert the specific metadata and other differences in each instruments data to the standard `~sunpy.map.GenericMap` interface.
These 'sources' also define things like the colormap and default normalization for each instrument.
These subclasses also provide a method, which describes to the `~sunpy.map.Map` factory which data and metadata pairs match its instrument.

.. automodapi:: sunpy.map.sources
    :no-main-docstr:
    :inherited-members:
