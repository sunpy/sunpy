from datetime import datetime

from pydantic import BaseModel, ConfigDict
from typing import Dict, List, Optional, Sequence, TypedDict, Any

# Pydantic models for VSO external APIs

class Provider(BaseModel):
	provider: str

class Source(BaseModel):
	source: str

class Instrument(BaseModel):
	instrument: str

class Detector(BaseModel):
	detector: str

class ProviderBase(BaseModel):
        provider: str

class SourceBase(BaseModel):
        source: str

class ProviderCreate(ProviderBase):
	provider: str

class ProviderUpdate(ProviderBase):
	provider:str

class SourceCreate(SourceBase):
	source: str

class SourceUpdate(SourceBase):
	source:str

class ProviderInDBBase(ProviderBase):
	provider: str

        model_config = ConfigDict(from_attributes = True)

class Provider(ProviderInDBBase):
	pass

class ProviderInDB(ProviderInDBBase):
	pass

class SourceInDBBase(SourceBase):
	source: str

	class Config:
		from_attributes = True

class Source(SourceInDBBase):
	pass

class SourceInDB(SourceInDBBase):
	pass

class InstrumentBase(BaseModel):
	instrument: str
	description: str = 'dummy description'

class InstrumentCreate(InstrumentBase):
	instrument: str
	description: str = 'dummy description'

class InstrumentUpdate(InstrumentBase):
	instrument: str
	description: str = 'dummy description'

class InstrumentInDBBase(InstrumentBase):
	instrument: str
	description: str = 'dummy description'

        model_config = ConfigDict(from_attributes = True)

class Instrument(InstrumentInDBBase):
	pass

class InstrumentInDB(InstrumentInDBBase):
	pass

class DetectorBase(BaseModel):
	detector: str
	description: str = 'dummy description'

class DetectorCreate(DetectorBase):
	detector: str
	description: str = 'dummy description'

class DetectorUpdate(DetectorBase):
	detector: str
	description: str = 'dummy description'

class DetectorInDBBase(DetectorBase):
	detector: str
	description: str = 'dummy description'

        model_config = ConfigDict(from_attributes = True)

class Detector(DetectorInDBBase):
	pass

class DetectorInDB(DetectorInDBBase):
	pass

class ListProviders(BaseModel):
	id: int
	providers: List[Provider]
	run_date: datetime = datetime.now()

class ListSources(BaseModel):
	id: int
	Sources: List[Source]
	run_date: datetime = datetime.now()

class listAllProviders(BaseModel):
        providers: List[Provider]
        run_date: datetime = datetime.now()

class listAllProvidersCreate(listAllProviders):
        providers: List[Provider]
        run_date: datetime = datetime.now()

class listAllProvidersUpdate(listAllProviders):
        providers: List[Provider]
        run_date: datetime = datetime.now()

class listAllSources(BaseModel):
        sources: List[Source]
        run_date: datetime = datetime.now()

class listAllSourcesCreate(listAllSources):
        sources: List[Source]
        run_date: datetime = datetime.now()

class listAllSourcesUpdate(listAllSources):
        sources: List[Source]
        run_date: datetime = datetime.now()

class listAllInstruments(BaseModel):
        instruments: List[Instrument]
        run_date: datetime = datetime.now()

class listAllInstrumentsCreate(listAllInstruments):
        instruments: List[Instrument]
        run_date: datetime = datetime.now()

class listAllInstrumentsUpdate(listAllInstruments):
        instruments: List[Instrument]
        run_date: datetime = datetime.now()

class listAllDetectors(BaseModel):
        detectors: List[Detector]
        run_date: datetime = datetime.now()

class listAllDetectorsCreate(listAllDetectors):
        detectors: List[Detector]
        run_date: datetime = datetime.now()

class listAllDetectorsUpdate(listAllDetectors):
        detectors: List[Detector]
        run_date: datetime = datetime.now()

#  Pydantic models for VSO external Data Provider APIs

class getDPoptions(BaseModel):
	"""
	Pydantic schema defining the validation of the endpoint /vso/getDPoptions
	"""
	provider: str
	results: [str | Optional[Dict[str, Any]]]

	run_date: datetime = datetime.now()

        model_config = ConfigDict(from_attributes = True, arbitrary_types_allowed = True)

class getDPoptionsCreate(getDPoptions):
	provider: str
	results: [str | Optional[Dict[str, Any]]]

	run_date: datetime = datetime.now()

class getDPoptionsUpdate(getDPoptions):
	provider: str
	results: [str | Optional[Dict[str, Any]]]

	run_date: datetime = datetime.now()

class getDPSources(BaseModel):
    """
    Pydantic schema defining the validation of the endpoint /vso/getDPSources
    which the path parameter provider is supplied by the User.
    The endnpoint returns the sources, typed as a List of data type Source, for the given provider.
    """
    provider: str
    sources: List[Source]
    run_date: datetime = datetime.now()


class getDPSourcesCreate(getDPSources):
    provider: str
    sources: List[Source]
    run_date: datetime = datetime.now()


class getDPSourcesUpdate(getDPSources):
    provider: str
    sources: List[Source]
    run_date: datetime = datetime.now()

class getDPInstruments(BaseModel):
    """
    Pydantic schema defining the validation of the endpoint /vso/getDPInstruments
    which the path parameter provider is supplied by the User.
    The endpoint returns the sources and instruments, typed as Lists of data type Source and Instrument, for the given provider.
    """
    provider: str
    sources: Dict[str, List[str]]

    run_date: datetime = datetime.now()

class getDPInstrumentsCreate(getDPInstruments):
    provider: str
    sources: Dict[str, List[str]]
    run_date: datetime = datetime.now()


class getDPInstrumentsUpdate(getDPInstruments):
    provider: str
    sources: Dict[str, List[str]]
    run_date: datetime = datetime.now()
