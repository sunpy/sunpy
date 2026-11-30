#!/bin/env python
import sys
import logging

import sunpy
from sunpy.net.cdaweb.helpers import _update_cdaweb_dataset_data
from sunpy.net.jsoc import JSOCClient
from sunpy.net.soar import SOARClient
from sunpy.net.solarnet import SOLARNETClient
from sunpy.net.vso import VSOClient

logger = logging.Logger(__name__)
logger.setLevel(logging.DEBUG)

handler = logging.StreamHandler(sys.stdout)
handler.setFormatter(logging.Formatter("%(message)s"))  # per-handler!
logger.addHandler(handler)

logger.info(f"Updating the attrs json files using sunpy {sunpy.__version__}...")


update_functions = {
    "VSO": VSOClient._update_vso_data,
    "JSOC": JSOCClient._update_jsoc_data,
    "SOAR": SOARClient._update_soar_data,
    "SOLARNET": SOLARNETClient._update_solarnet_data,
    "CDAWeb": _update_cdaweb_dataset_data,
}

for name, update_func in update_functions.items():
    try:
        logger.info(f"Updating {name} json...")
        update_func()
    except Exception:
        logger.exception(f"Failed to update {name}")

logger.info("Done. Don't forget to update the doctests.")
