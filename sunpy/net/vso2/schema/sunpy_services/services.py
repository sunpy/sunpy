import json
from datetime import datetime

from pydantic import BaseModel, ConfigDict, Field, AfterValidator, ValidationError, model_validator
from typing import Annotated, Dict, List, Optional, TypedDict, Any

# Pydantic models for VSO external APIs

class vso2SearchRequest(BaseModel):
    """
    The Pydantic model defining a VSO 2.0 search
    """
    def validate_instrument(instrument: str) -> str:
        vso_data = VSOdata()
        instruments = vso_data.instrument
        for inst in instruments:
            if instrument == inst[0]:
               return instrument
        raise ValueError(f'{instrument} is not a valid instrument.')

    provider: Annotated[Optional[str], Field(alias='Provider')] = None
    source: Annotated[Optional[str], Field(alias='Source')] = None
    instrument: Annotated[str, Field(alias='Instrument'), AfterValidator(validate_instrument)] = None
    time: Dict[str, datetime] = None
    start_time: Annotated[ datetime, Field(alias='Start Time')] = None
    end_time: Annotated[ datetime, Field(alias='End Time')] = None
    sample: Annotated[Optional[int|float], Field(alias='Sample')] = None
    pixels: Annotated[Optional[int], Field(alias='Pixels')] = None
    physobs: Annotated[Optional[str], Field(alias='Physobs')] = None
    wave: Annotated[Dict[str, int|float|str], Field(alias='Wavelength')] = None
    wavetype: Annotated[str, Field(alias='Wavetype')] = None 
    extent: Annotated[Optional[str], Field(alias='Extent Type')] = None
    field: Annotated[ Optional[str], Field(alias='Field')] = None
    level: Annotated[Optional[str], Field(alias='Level')] = None
    resolution: Annotated[ Optional[str], Field(alias='Resolution')] = None
    detector: Annotated[ Optional[str], Field(alias='Detector')] = None
    filter: Annotated[ Optional[str], Field(alias='Filter')] = None
    quicklook: Annotated[ Optional[str], Field(alias='Quicklook')] = None
    pscale: Annotated[ Optional[str], Field(alias='Pscale')] = None
    size: Annotated[ Optional[float], Field(alias='Size')] = None
    fileid: Annotated[ Optional[str], Field(alias='FileID')] = None
    filename: Annotated[ Optional[str], Field(alias='Filename')] = None

class searchRequest(BaseModel):
    """
    The Pydantic schema defining the validation of the endpoint /vso/search which initiates a search for VSO data.

    Under development
    """
    query: Dict[str, Any]

    run_date: datetime = datetime.now()

    @model_validator(mode='before')
    @classmethod
    def validate_to_json(cls, value):
        print('Value = ' + str(value))
        if isinstance(value, str):
            return cls(**json.loads(value))
        return value

class searchResponse(BaseModel):
    """
    The Pydantic schema defining the validation of the response of the endpoint /vso/search to a earch for VSO data.

    Under development
    """
    date_obs: datetime
    date_end: datetime
    wavemin: float
    wavemax: float
    wavetype: str
    physobs: str
    source: str
    instrument: str
    extent_type: str

    run_date: datetime = datetime.now()

    model_config = ConfigDict(from_attributes = True, arbitrary_types_allowed = True)

class searchResponses(BaseModel):
    """
    Under development
    """
    search_results:  Dict[str, List[searchResponse]]
    no_results: int

    model_config = ConfigDict(from_attributes = True, arbitrary_types_allowed = True)

    run_date: datetime = datetime.now()

#   getData Request and Response schemas 

class getDataRequest(BaseModel):
    """
    The Pydantic schema defining the body of the request to be sent to the endpoint /vso/get_data to request specific sets of files from VSO 2.0
    """

    source: str = None
    instrument: str = None
    fileid: str = None

class getDataRequests(BaseModel):
    """
    The Pydantic schema defining the request to be sent to the endpoint /vso/get_data to request specific sets of files from VSO 2.0
    """

    request: Dict[str, List[getDataRequest]] = None

class getDataResponse(BaseModel):
    """
    The Pydantic schema defining the reqsponse to the client from the endpoint /vso/get_data to request specific sets of files from VSO 2.0
    """

    provider: str = None
    source: str = None
    instrument: str = None
    fileid: str = None

class getDataResponses(BaseModel):
    """
    The Pydantic schema defining the response returned by the endpoint /vso/get_data from VSO 2.0
    """

    results: List[getDataResponse] = None
    no_results: int = None
    no_missing: int = None

    run_date: datetime = datetime.now()
