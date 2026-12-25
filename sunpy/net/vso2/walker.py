import json

from sunpy.net.attr import AttrAnd, AttrOr, AttrWalker
from sunpy.net import _attrs
from sunpy.net import attr as _attr
from ..attr import Range, SimpleAttr, ValueAttr

from sunpy.net.attrs import Time, Instrument
from .attrs import Extent

from .schema.sunpy_services.services import vso2SearchRequest

_TIMEFORMAT = '%Y%m%d%H%M%S'

walker = AttrWalker()

@walker.add_applier(_attr.ValueAttr)
def _apply(wlk, root, block):
    """ Implementation detail. """
    for k, v in root.attrs.items():
        name = k[0]
        subkey = k[1:]

        if subkey:
            if len(subkey) != 1:
                raise ValueError("Can't parse double nested ValueAttr")
            subkey = subkey[0]

            if block[name]:
                block[name].update({subkey: v})
            else:
                block[name] = {subkey: v}
        else:
            block[name] = v

@walker.add_creator(AttrOr)
def create_or(wlk, tree):
    results = []
    for sub in tree.attrs:
        results.append(wlk.create(sub))
    return results

@walker.add_creator(ValueAttr, AttrAnd)
def create_and(wlk, tree, api):
    param_dict = {}
    vso2_request = api()
    value = json.loads(vso2_request.model_dump_json())
    wlk.apply(tree, api, value)
    return [value]

@walker.add_applier(AttrAnd)
def apply_and(wlk, and_attr, api, queryblock):
    for attr in and_attr.attrs:
        wlk.apply(attr, queryblock)


@walker.add_applier(_attrs.Time)
def apply_timerange(wlk, time_attr, param_dict):
    param_dict['begin_time'] = time_attr.start
    param_dict['end_time'] = time_attr.end
    param_dict['near_time'] = time_attr.near

# Converters take a type unknown to the walker and convert it into one
# known to it. All of those convert types into ValueAttrs, which are
# handled above by just assigning according to the keys and values of the
# attrs member.
walker.add_converter(Extent)(
    lambda x: _attr.ValueAttr(
        {('extent', k): v for k, v in vars(x).items()}
    )
)

walker.add_converter(_attrs.Time)(
    lambda x: _attr.ValueAttr({
        ('time', 'start'): x.start.strftime(_TIMEFORMAT),
        ('time', 'end'): x.end.strftime(_TIMEFORMAT),
        ('time', 'near'): (
            x.near.strftime(_TIMEFORMAT) if x.near is not None else None),
    })
)

walker.add_converter(_attr.SimpleAttr)(
    lambda x: _attr.ValueAttr({(x.__class__.__name__.lower(), ): x.value})
)

walker.add_converter(_attrs.Wavelength)(
    lambda x: _attr.ValueAttr({
        ('wave', 'wavemin'): x.min.value,
        ('wave', 'wavemax'): x.max.value,
        ('wave', 'waveunit'): x.unit.name,
    })
)
