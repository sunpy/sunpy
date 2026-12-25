import httpx, pytest, json, requests, mock

from sunpy.net.vso2.vso2 import VSO2Client
from sunpy.net import Fido, attrs as a
import astropy.units as u

from sunpy.net.attr import AttrAnd, AttrOr, AttrWalker
from sunpy.net import _attrs
from sunpy.net.attr import and_
from sunpy.net import attr, attrs

from sunpy.net.dataretriever import GenericClient

from sunpy.tests.helpers import skip_jsoc
from sunpy.tests.mocks import MockObject
from sunpy.time import parse_time
from sunpy.util.exceptions import SunpyConnectionWarning, SunpyDeprecationWarning, SunpyUserWarning

@pytest.fixture(scope="session")
def client():
    client = VSO2Client()
    return client

#  Unit tests of GET endpoints

def test_getAllProviders(client):
    response = client.getAllProviders()
    assert len(response) == 29
    assert isinstance(response, list)

def test_getAllProvidersWithSources(client):
    response = client.getAllProvidersWithSources()
    assert len(response) == 29
    assert isinstance(response, list)

def test_getAllSources(client):
    response = client.getAllSources()
    assert len(response) == 66
    assert isinstance(response, list)

def test_getAllSourcesWithInstruments(client):
    response = client.getAllSourcesWithInstruments()
    assert len(response) == 66
    assert isinstance(response, list)

def test_getAllInstruments(client):
    response = client.getAllInstruments()
    assert len(response) == 100
    assert isinstance(response, list)

def test_getAllInstrumentsWithDesc(client):
    response = client.getAllInstrumentsWithDesc()
    assert len(response) == 277
    assert isinstance(response, list)

def test_getAllDetectors(client):
    response = client.getAllDetectors()
    assert len(response) == 100
    assert isinstance(response, list)

#   Unit tests of POST endpoints

def test_getDPoptions(client):
    response = client.getDPoptions('SSC')
    result = response.model_dump_json()
    results = json.loads(result)
    options = json.loads(results['results']['STEREO_A']['SECCHI1']['options'])
    assert isinstance(results['results'], dict)
    assert options['wave'] == True

def test_getDPProvider(client):
    response = client.getDPoptions('NSO')
    result = response.model_dump_json()
    results = json.loads(result)
    assert isinstance(results['results'], dict)

def test_getDPSources(client):
    response = client.getDPoptions('SDAC')
    result = response.model_dump_json()
    results = json.loads(result)
    assert isinstance(results['results'], dict)

def test_getDPInstruments(client):
    response = client.getDPoptions('ESA')
    result = response.model_dump_json()
    results = json.loads(result)
    assert isinstance(results['results'], dict)

#   Unit test of on-demand Health Report

def test_getDPhealth(client):
    response = client.getDPhealth('LONGWAVE-LOBE-06')
    assert isinstance(response['details'], dict)
    assert response['details']['count'] == 145
    assert response['status'] == 'OK'
    assert response['status_code'] == 200

#   Unit test of queries

def test_getQuery(client):
    results = Fido.search(a.Time("2006-04-12 00:00:00", "2006-04-12 20:00:00"), a.Instrument("LONGWAVE-LOBE-06"))
    assert len(results) == 2
    assert len(results[1]) == 145

#   Unit test of GetData

def test_getData(client):
    results = Fido.search(a.Time("2006-04-12 00:00:00", "2006-04-12 20:00:00"), a.Instrument("LONGWAVE-LOBE-06"))
    files = Fido.fetch(results[1,0:3])
    assert len(files) == 3

#  Unit tests of Walker attributes

@pytest.fixture(scope="session")
def walker():
    walker = AttrWalker()
    return walker

class Search(object):

    @classmethod
    def query(cls, *query, **kwargs):
        pass

def new_query(cls, *query, **kwargs):
    query = and_(*query)
    return query

def test_Search(walker):
    with mock.patch.object(Search, 'query', new=new_query):
        attr.Attr.update_values({ GenericClient: { attrs.Instrument: [( 'LONGWAVE-WAVE-06', 'EUNIS instrument LOGWAVE=LOBE-06') ],
                                                   attrs.Time: [ ("2006-04-12 00:00:00", "2006-04-12 20:00") ] } })
        attr.Attr._attr_registry[attrs.Instrument, attrs.Time]
        eunis_query = ( attrs.Instrument, attrs.Time)
        obj = Search()
        result = obj.query(eunis_query)
        assert len(result) == 2
