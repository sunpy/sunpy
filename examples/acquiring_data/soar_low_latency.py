"""
======================================
Searching for low-latency data in SOAR
======================================

This example shows how to search the Solar Orbiter Archive (SOAR) for
low-latency data using `~sunpy.net.Fido`.
"""

# sphinx_gallery_tags = ["Acquiring Data", "SOAR", "Solar Orbiter"]

import sunpy.net.attrs as a
from sunpy.net import Fido

###############################################################################
# Pass ``a.Level("LL02")`` explicitly to select LL02 low-latency data for
# the ``epd-het-asun-rates`` product.

result = Fido.search(
    a.Time("2020-11-13", "2020-11-14"),
    a.Level("LL02"),
    a.soar.Product("epd-het-asun-rates"),
)
result

###############################################################################
# Uncomment the following line to download the matching files.

# files = Fido.fetch(result)
