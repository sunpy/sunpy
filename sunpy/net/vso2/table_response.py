"""
Classes and helper functions for VSO2 responses.
"""
from collections import defaultdict
from collections.abc import Mapping
from abc import ABC, abstractmethod

import numpy as np, json

import astropy.units as u
from astropy.table import TableAttribute, QTable
from astropy.time import Time

from sunpy.net.base_client import QueryResponseTable
from sunpy.time import parse_time

from .schema.sunpy_services.services import vso2SearchRequest, searchRequest, searchResponses, searchResponse, getDataRequest, getDataRequests, getDataResponses

__all__ = ['VSO2QueryResponseTable']


def iter_sort_response(response):
    """
    Sorts the VSO2 query results by their start time.

    Parameters
    ----------
    response : `QueryResponse`
        A RESTful response of a VSO2 query result

    Returns
    -------
    `list`
        Sorted record items w.r.t. their start time.
    """
    has_time_recs = list()
    has_notime_recs = list()
    for prov_item in response.provideritem:
        if not hasattr(prov_item, 'record') or not prov_item.record:
            continue
        if not hasattr(prov_item.record, 'recorditem') or not prov_item.record.recorditem:
            continue
        rec_item = prov_item.record.recorditem
        for rec in rec_item:
            if hasattr(rec, 'time') and hasattr(rec.time, 'start') and rec.time.start is not None:
                has_time_recs.append(rec)
            else:
                has_notime_recs.append(rec)
    has_time_recs = sorted(has_time_recs, key=lambda x: x.time.start)
    all_recs = has_time_recs + has_notime_recs
    return all_recs

class VSO2QueryResponseTable(object):
    def __init__(self, query_results, client) -> None:
       self.query_results = query_results

       self.hide_keys = ['Filename', 'FileID', 'fileurl', 'Info Required']
       self.errors = TableAttribute(default=[])
       self.size_column = 'Size'
       searchAPI = vso2SearchRequest()
       search_cols = json.loads(searchAPI.model_dump_json(by_alias=True))
       self.colnames = search_cols.keys()

    @classmethod
    def responses(cls, responses, client, _sort=True):
       stimes       = list()
       etimes       = list()
       sources      = list()
       providers    = list()
       instruments  = list()
       waves        = list()
       physobs      = list()
       wavetypes    = list()
       extent_types = list()
       sizes        = list()
       fileids      = list()
       filenames    = list()
       for provider in responses:
          for row in responses[provider]:
             stimes.append(row['date_obs'])
             etimes.append(row['date_end'])
             providers.append(provider)
             sources.append(row['source'])
             instruments.append(row['instrument'])
             waves.append(u.Quantity([float(row['wavemin']), float(row['wavemax'])], unit=row['waveunit']))
             physobs.append(row['physobs'])
             wavetypes.append(row['wavetype'])
             extent_types.append(row['extent_type'])
             sizes.append(row['file_size'])
             fileids.append(row['fileid'])
             filenames.append(row['filename'])
       table = QTable( { 'Start Time': stimes,
                         'End Time': etimes,
                         'Source': sources,
                         'Instrument': instruments,
                         'Wavelength': waves,
                         'Provider': providers,
                         'Physobs': physobs,
                         'Wavetype': wavetypes,
                         'Extent Type': extent_types,
                         'Size': sizes,
                         'FileID': fileids,
                         'Filename': filenames
                       })
       return table

    @property
    @abstractmethod
    def colnames(self):
       """
       Dummy string
       """

    @colnames.setter
    @abstractmethod
    def colnames(self, value):
        pass
