"""PROBA2 Map subclass definitions"""
from sunpy.map.mapbase import GenericMap

__all__ = ['SWAPMap']


class SWAPMap(GenericMap):
    """PROBA2 SWAP Image Map.

    The Sun Watcher using Active Pixel System detector and Image Processing (SWAP)
    SWAP provides images of the solar corona at about 17.4 nm, a bandpass
    that corresponds to a temperature of roughly 1 million degrees,
    with a cadence of 1 image per 1-2 minutes, and field of view (FOV) of 54 arcmin.
    It is derived from the SOHO EIT telescope concept design.

    PROBA2 was launched on 2 November 2009.

    References
    ----------
    * `Proba2 SWAP Science Center <https://proba2.sidc.be/index.php>`__
    * `Fits headers reference <https://proba2.sidc.be/data/SWAP/level0>`__

    Examples
    --------
    .. plot::
        :include-source:
        :context: reset

        import sunpy.map
        import astropy.units as u
        from sunpy.data.sample import SWAP_LEVEL1_IMAGE
        swap_map = sunpy.map.Map(SWAP_LEVEL1_IMAGE)
        swap_map.plot(clip_interval=(1, 99)*u.percent)
    """

    def __init__(
        self,
        data,
        wcs=None,
        uncertainty=None,
        mask=None,
        meta=None,
        unit=None,
        copy=False,
        psf=None,
        *,
        extra_coords=None,
        global_coords=None,
        plot_settings=None,
        **kwargs,
    ):
        super().__init__(
            data=data,
            wcs=wcs,
            uncertainty=uncertainty,
            mask=mask,
            meta=meta,
            unit=unit,
            copy=copy,
            psf=psf,
            extra_coords=extra_coords,
            global_coords=global_coords,
            plot_settings=plot_settings,
            **kwargs,
        )

        self._nickname = self.detector
        self.plot_settings['cmap'] = 'sdoaia171'

    @property
    def observatory(self):
        return "PROBA2"

    @property
    def detector(self):
        return "SWAP"

    @classmethod
    def is_datasource_for(cls, data, header, **kwargs):
        """Determines if header corresponds to an SWAP image"""
        return header.get('instrume') == 'SWAP'
