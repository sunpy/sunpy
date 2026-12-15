.. _sunpy-how-to-convert-map-units:

***************************************
Convert the units of a `~sunpy.map.Map`
***************************************

To convert the data of a map to a different unit, use :meth:`~ndcube.NDCube.to`.
This returns a new map with the data scaled and the ``BUNIT`` metadata updated to match.
For example, to convert an HMI magnetogram from gauss to tesla:

.. code-block:: python

    >>> import astropy.units as u
    >>> import sunpy.data.sample
    >>> import sunpy.map

    >>> hmi_map = sunpy.map.Map(sunpy.data.sample.HMI_LOS_IMAGE)  # doctest: +REMOTE_DATA +IGNORE_WARNINGS
    >>> hmi_map.unit  # doctest: +REMOTE_DATA
    Unit("G")
    >>> hmi_tesla = hmi_map.to(u.T)  # doctest: +REMOTE_DATA
    >>> hmi_tesla.unit  # doctest: +REMOTE_DATA
    Unit("T")

Any uncertainty is converted to the new units, and the mask is kept.
