import os, sys, json, inspect, pprint
import requests
from abc import ABC, abstractmethod

from pathlib import Path
from functools import partial

from pydantic import ValidationError
from pydantic_client import RequestsWebClient, get, post
from typing import Dict, List, Optional

from astropy.table import vstack

from sunpy import config, log
from sunpy.net.attr import and_
from sunpy.net import _attrs as core_attrs
from sunpy.util.net import slugify
from sunpy.util.parfive_helpers import Downloader, Results

from ..base_client import BaseClient, QueryResponseTable, QueryResponseRow
from .legacy_response import QueryResponse
from .table_response import VSO2QueryResponseTable
from .walker import walker
from .._attrs import Time

from ..attr import AttrAnd, AttrWalker

import attrs
from .exceptions import (
    DownloadFailed,
    MissingInformation,
    MultipleChoices,
    NoData,
    UnknownMethod,
    UnknownStatus,
    UnknownVersion,
)

from .schema.basic_services.services import listAllProviders, listAllSources, listAllInstruments, listAllDetectors, getDPoptions, getDPSources, getDPInstruments
from .schema.sunpy_services.services import vso2SearchRequest, searchRequest, searchResponses, getDataRequest, getDataRequests, getDataResponses

class VSOAPIClient(RequestsWebClient):
    def __init__(self):
        super().__init__( base_url="http://vso04.nispdc.nso.edu:8080" )

    @get("vso/listAllProviders")
    def get_listAllProviders(self) -> listAllProviders:
       pass

    @get("vso/listAllSources")
    def get_listAllSources(self) -> listAllSources:
       pass

    @get("vso/listAllDetectors")
    def get_listAllDetectors(self) -> listAllDetectors:
       pass

    @get("vso/listAllInstruments")
    def get_listAllInstruments(self) -> listAllInstruments:
       pass

    @get("vso/getDPoptions/{provider}?source&instrument")
    def get_DPoptions(self, provider: str, source: Optional[str] = None, instrument: Optional[str] = None) -> getDPoptions:
       pass

    @get("vso/getDPSources/{provider}")
    def get_DPSources(self, provider: str) -> getDPSources:
       pass

    @get("vso/getDPInstruments/{provider}?source&instrument")
    def get_DPInstruments(self, provider: str, source: Optional[str] = None, instrument: Optional[str] = None) -> getDPInstruments:
       pass

    @post("/vso/search/{query:Dict[str, Any]}")
    def post_search(self, query: searchRequest) -> searchResponses:
       pass

    @post("/vso/get_data/{request: getDataRequests}")
    def post_get_data(self, request: getDataRequests) -> getDataResponses:
       pass

class VSO2Client(BaseClient):
    def __init__(self) -> None:
       vso2_base = 'http://vso04.nispdc.nso.edu:8080/'
       prefix = 'vso/'
       self.endpoint = vso2_base + prefix
       self.search_api = vso2SearchRequest
       self.getData_api = getDataRequests

    @classmethod
    def _can_handle_query(cls, *query):
        required = {core_attrs.Time}
        # Get all classes in core_attrs and attrs
        optional = {value for (name, value) in inspect.getmembers(core_attrs) if
                    name in core_attrs.__all__}
        optional.update(value for (name, value) in inspect.getmembers(attrs) if
                        name in attrs.__all__)
        return cls.check_attr_types_in_query(query, required, optional)

    @classmethod
    def _attrs_module(cls):
        return 'vso2', 'sunpy.net.vso2.attrs'

    @classmethod
    def register_values(cls):
        # We always use the local file for now.
        return cls.load_vso_values()

    @staticmethod
    def load_vso_values():
        """
        We take this list and register all the keywords as corresponding Attrs.

        Returns
        -------
        dict
            The constructed Attrs dictionary ready to be passed into Attr registry.
        """
        from sunpy.net import attrs as a

        here = os.path.dirname(os.path.realpath(__file__))
        with open(os.path.join(here, 'data', 'attrs.json')) as attrs_file:
            keyword_info = json.load(attrs_file)

        # Now to traverse the saved dict and give them attr keys.
        attrs = {}
        for key, value in keyword_info.items():
            attr = getattr(a, key.capitalize(), None)
            if attr is None:
                attr = getattr(a.vso, key.capitalize())
            attrs[attr] = value
        return attrs

#   FastAPI GET endpoints

    def getAllProviders(self) -> List[str]:
       provider_endpoint = 'listAllProviders'
       apiclient = VSOAPIClient()
       results = apiclient.get_listAllProviders()
       providers = list()
       for p in results.providers:
          provider = p.provider
          providers.append(provider)
       return providers

    def getAllSources(self) -> List[str]:
       source_endpoint = 'listAllSources'
       apiclient = VSOAPIClient()
       results = apiclient.get_listAllSources()
       sources = list()
       for s in results.sources:
          source = s.source
          sources.append(source)
       return (sources)

    def getAllInstruments(self):
       instrument_endpoint = 'listAllInstruments'
       apiclient = VSOAPIClient()
       results = apiclient.get_listAllInstruments()
       instruments = list()
       for i in results.instruments:
          instrument = dict()
          instrument[i.instrument] = i.description
          instruments.append(instrument)
       return instruments

    def getAllDetectors(self):
       instrument_endpoint = 'listAllInstruments'
       apiclient = VSOAPIClient()
       results = apiclient.get_listAllDetectors()
       detectors = list()
       for d in results.detectors:
          detector = dict()
          detector[d.detector] = d.description
          detectors.append(detector)
       return detectors

    def getDPoptions(self, provider, source:str = None, instrument:str = None):
       options_endpoint = 'getDPoptions/'
       apiclient = VSOAPIClient()
       results = apiclient.get_DPoptions(provider, source, instrument)
       return results

    def getDPSources(self, provider):
       sources_endpoint = 'getDPSources/'
       apiclient = VSOAPIClient()
       results = apiclient.get_DPSources(provider)
       sources = list()
       return results.sources[0].source

    def getDPInstruments(self, provider, source:str = None, instrument: str = None):
       instrument_endpoint = 'getDPInstruments/'
       apiclient = VSOAPIClient()
       results = apiclient.get_DPInstruments(provider, source, instrument)
       return results

#   FastAPI POST search endpoints

    def search(self, *query, **kwargs):
       """
       This method takes a User's query as Attrs and converts it to a search query
       that can be sent to the VSO 2.0 for processing.
       When invoked within Fido as Fido.search, the method returns a UnifiedResponse table
       """
       search_endpoint = 'search/{query:Dict[str, Any]}?limit=5000'

       query = and_(*query)
       queries = walker.create(query, self.search_api)
       for vso2_query in queries:
           try:
               vso2_validation = vso2SearchRequest(instrument=vso2_query['instrument'])
           except ValidationError as err:
               print(err)
               exit(0)
           r = requests.post(self.endpoint + search_endpoint, json="{\"query\": " + json.dumps(vso2_query) + "}")
           results = r.json()
           search_results = results['search_results']
           vso2_table = VSO2QueryResponseTable(search_results, client=self)
           query_response = vso2_table.responses(responses=search_results, client=self)
           table = vstack(query_response)
           qrt = QueryResponseTable(table, client=self)
           qrt.hide_keys = ['URL', 'Filename', 'FileID']
           return qrt

    @staticmethod
    def mk_filename(pattern, request_dict, resp, url):
        """
        Generate the best possible (or least-worse) filename for a VSO 2.0 download.

        * Use the ``content-disposition`` header.
        * Use `fileid` to generate a file name if content-disposition fails
        * If everything else fails use the last segment of the URL and hope.
        """
        name = None
        if resp:
            cdheader = resp.headers.get("Content-Disposition", None)
            if cdheader:
                _, params = cgi.parse_header(cdheader)
                name = params.get('filename', "")
                # Work around https://github.com/sunpy/sunpy/issues/3372
                if name.count('"') >= 2:
                    name = name.split('"')[1]

        if name is None:
            # Advice from the VSO is to fallback to providerid + fileid for a filename
            # As it's possible multiple providers give the same fileid.
            # However, I haven't implemented this yet as it would be a breaking
            # change to the filenames we expect.
            fileid = request_dict['fileid']

            # Some providers make fileid a path
            # Some also don't specify a file extension, but not a lot we can do
            # about that.
            name = fileid.split("/")[-1]

        # If somehow we have got this far with an empty string, fallback to url segment
        if not name:
            name = url.split('/')[-1]

        # Remove any not-filename appropriate characters
        name = slugify(name)

        # If absolutely everything else fails make a filename based on download time
        if not name:
            name = f"vso_file_{datetime.datetime.now().strftime('%Y%m%d%H%M%S%f')}"

        fname = pattern.format(file=name, **request_dict)
        return fname

    def fetch(self, query_response, path=None, methods=None, site=None,
              progress=True, overwrite=False, downloader=None, wait=True):
        """
        This method fetches the data selected by the User from the VSO 2.0
        If the User has specified placeholders such as {instrument} or {wavelength}
        in the command line argument path, the files will be copied to the specified
        placeholder.
        """
        get_data_endpoint = 'get_data/{request:Dict[str, Any]}?limit=50'

        if path is None:
            path = Path(config.get('downloads', 'download_dir')) / '{file}'
        elif isinstance(path, (str, os.PathLike)) and '{file}' not in str(path):
            path = Path(path) / '{file}'
        else:
            path = Path(path)
        path = path.expanduser()

        dl_set = True
        if not downloader:
            dl_set = False
            downloader = Downloader(progress=progress, overwrite=overwrite )
            downloader.max_conn = 10
            downloader.max_splits = 10

        if isinstance(query_response, (QueryResponse, list)):
            query_response = VSO2QueryResponseTable.response(query_response,
                                                            client=self,
                                                            _sort=False)

        # Adding the site parameter to the info
        info = {}
        if site is not None:
            info['site'] = site

        # Map from UnifiedResponse table to VSO 2.0 request attributes
        key_map = dict()
        key_map['Start Time']  = 'start_time'
        key_map['End Time']    = 'end_time'
        key_map['Provider']    = 'provider'
        key_map['Source']      = 'source'
        key_map['Instrument']  = 'instrument'
        key_map['Wavelength']  = 'wavelength'
        key_map['Physobs']     = 'physobs'
        key_map['Wavetype']    = 'wavetype'
        key_map['Extent Type'] = 'extent_type'
        key_map['FileID']      = 'fileid'
        key_map['Filename']    = 'filename'
        key_map['Size']        = 'size'

        gdrequests = list()
        for qr in query_response:
           gdrequest = dict()
           for key in qr.keys():
               if key_map[key] not in ['provider', 'source', 'instrument', 'fileid']: continue
               gdrequest[key_map[key]] = str(qr[key])
           gdrequests.append(gdrequest)
 
        gdr = dict()
        gdr[str(provider)] = gdrequests

        request_dict = dict()
      
        dl = requests.post(self.endpoint + get_data_endpoint, json="{\"request\": " + json.dumps(gdr) + "}")
        results = dl.json()
        status_code = str(dl.status_code)

        res = results['results']

        for provider in res:
           for qr in res[provider]:
               results = self.download(
                              'URL',
                              qr['fileid'],
                              path,
                              downloader,
                              overwrite,
                              str(path),
                              qr,
                         )

        return results

    def download(self, method, url, path, downloader, overwrite, *args):
        """ Enqueue a file to be downloaded, extra args are passed to ``mk_filename``"""
        return downloader.enqueue_file(url, path=path, overwrite=overwrite, filename=partial(self.mk_filename, *args))

        raise NoData
