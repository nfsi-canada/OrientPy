"""
Synthetic round-trip tests for the BNG and DL methods.

A sensor with a known azimuth of H1 (clockwise from North, with H2
90 degrees clockwise from H1) records ground motion polarized along
the source-station path. Both methods should recover that azimuth.
"""

from unittest.mock import Mock

import stdb
import numpy as np
import scipy.signal as sig
from importlib.resources import files
from obspy import Trace, Stream, UTCDateTime
from obspy.core.event import Event, Origin, Magnitude
import pytest

from orientpy import BNG, DL, utils

dbfile = str(files('orientpy') / 'examples/data/LOBS3.pkl')

T0 = UTCDateTime(2015, 1, 1)


def get_sta():
    db, stkeys = stdb.io.load_db(fname=dbfile, keys=['LOBS3'])
    return db[stkeys[0]]


def get_event(lat, lon, dep=20.e3, mag=7.):
    ev = Event()
    ev.origins.append(
        Origin(time=T0, latitude=lat, longitude=lon, depth=dep))
    ev.magnitudes.append(Magnitude(mag=mag))
    return ev


def sensor_stream(sta, trN, trE, trZ, H1_azimuth):
    """
    Project ground motion (N, E, Z) onto a sensor with components 1, 2, Z
    where H1 points toward `H1_azimuth` and H2 is 90 degrees clockwise.
    """
    a = np.radians(H1_azimuth)
    h1 = trN*np.cos(a) + trE*np.sin(a)
    h2 = -trN*np.sin(a) + trE*np.cos(a)
    st = Stream()
    for comp, data in zip(['Z', '1', '2'], [trZ, h1, h2]):
        st.append(Trace(data=data, header={
            'network': sta.network, 'station': sta.station,
            'channel': sta.channel + comp, 'delta': 1.,
            'starttime': T0}))
    return st


@pytest.mark.parametrize("H1_azimuth", [0., 35., 160., 250., 330.])
def test_bng_round_trip(H1_azimuth):
    sta = get_sta()
    bng = BNG(sta)
    assert bng.add_event(get_event(-10., 160.), gacmin=5., gacmax=180.,
                         returned=True)
    baz = bng.meta.baz

    # P wave arriving at t = 60 s: vertical up, radial away from source
    dts = 60.
    t = np.arange(0., 2*dts, 1.)
    rng = np.random.default_rng(0)
    tau = (t - dts - 5.)/4.
    u = 1.e3*(1. - tau**2)*np.exp(-0.5*tau**2)
    trZ = u + rng.standard_normal(len(t))
    trN = -u*np.cos(np.radians(baz)) + rng.standard_normal(len(t))
    trE = -u*np.sin(np.radians(baz)) + rng.standard_normal(len(t))
    bng.data = sensor_stream(sta, trN, trE, trZ, H1_azimuth)

    bng.calc(0.1, dts, [-5., 15.])
    assert abs((bng.meta.phi - H1_azimuth + 180.) % 360. - 180.) < 1.
    assert bng.meta.snr > 10.


def test_dlcalc_does_not_modify_stream():
    sta = get_sta()
    rng = np.random.default_rng(1)
    n = 4*3600
    st = sensor_stream(sta, *[1.e3*rng.standard_normal(n)
                              for i in range(3)], 0.)
    st0 = st.copy()
    A = np.array([[40., 3.8]])
    utils.DLcalc(st, 40., 0.045, 0.035, 5000., 30., A, winlen=20.)
    for tr, tr0 in zip(st, st0):
        np.testing.assert_array_equal(tr.data, tr0.data)


@pytest.mark.parametrize("H1_azimuth", [20., 200.])
def test_dl_round_trip(H1_azimuth):
    sta = get_sta()
    dl = DL(sta)
    assert dl.add_event(get_event(-10., 160.), gacmin=5., gacmax=180.,
                        returned=True)
    baz = dl.meta.baz

    # Rayleigh-wave-like motion for R1: radial (toward the source)
    # in quadrature with the vertical, i.e. Hilbert(Z) = R
    n = 4*3600
    rng = np.random.default_rng(2)
    R = 1.e3*rng.standard_normal(n)
    Z = -np.imag(sig.hilbert(R))
    trN = R*np.cos(np.radians(baz))
    trE = R*np.sin(np.radians(baz))
    dl.data = sensor_stream(sta, trN, trE, Z, H1_azimuth)

    dl.calc()
    err = (dl.meta.R1phi - H1_azimuth + 180.) % 360. - 180.
    assert np.all(np.abs(err) < 2.)
    assert np.all(dl.meta.R1cc > 0.9)


def test_meta_depth_in_km():
    sta = get_sta()
    dl = DL(sta)
    dl.add_event(get_event(-10., 160., dep=800.), gacmin=5., gacmax=180.,
                 depmax=150.)
    assert dl.meta.dep == pytest.approx(0.8)
    assert dl.meta.accept


def test_catclean_only_flags_nearby_times():
    from obspy.core.event import Catalog
    cat = Catalog()
    for dt, mag in [(0., 7.), (600., 6.), (-5.*86400., 6.)]:
        ev = get_event(-10., 160., mag=mag)
        ev.origins[0].time = T0 + dt
        cat.append(ev)
    reps = np.unique(utils.catclean(cat))
    # Aftershock 10 minutes later is a repeat; event 5 days earlier is not
    assert list(reps) == [1]


@pytest.mark.parametrize('locations, expected', [
    ('00', ['00']), ('AB', ['AB']), ('', ['']), ('--', ['']),
    (['10', '00'], ['10', '00']), (('--', 'AB'), ['', 'AB']),
    ([], ['']),
])
def test_location_codes(locations, expected):
    from orientpy import io

    sta = get_sta()
    sta.location = locations[:]
    x = np.arange(121., dtype=float)
    stream = sensor_stream(sta, x, x, x, 0.)
    client = Mock()
    client.get_waveforms.side_effect = [Stream()] * (len(expected) - 1) + [stream]
    err, data = io.download_data(client, sta, T0, T0 + 119.)
    calls = client.get_waveforms.call_args_list
    assert [c.kwargs['location'] for c in calls] == expected
    assert not err and len(data) == 3
    assert sta.location == locations


@pytest.mark.parametrize('method', ['bng', 'dl'])
@pytest.mark.parametrize('convention', [2, 3, 4])
def test_horizontal_order_cli(tmp_path, monkeypatch, method, convention):
    """Both H2 conventions must recover the same H1 azimuth."""
    from obspy.core.event import Catalog
    from orientpy.scripts import bng_calc, dl_calc

    sta = get_sta()
    event = get_event(-10., 160.)
    client = Mock()
    client.get_events.return_value = Catalog([event])
    script = bng_calc if method == 'bng' else dl_calc
    monkeypatch.setattr(script, 'FDSN_Client', lambda **kwargs: client)
    parse = (bng_calc.get_bng_calc_arguments if method == 'bng'
             else dl_calc.get_dl_calc_arguments)
    args = parse([dbfile, '--keys', 'LOBS3', '--coord-system', str(convention)])
    args.saveloc = str(tmp_path)
    args.new_sr = None

    sensor = BNG(sta) if method == 'bng' else DL(sta)
    sensor.add_event(event, gacmin=5., gacmax=180.)
    baz = np.radians(sensor.meta.baz)
    rng = np.random.default_rng(8)
    if method == 'bng':
        args.wlen, args.tt, args.bp = 60., [-5., 15.], None
        t = (np.arange(120.) - 65.) / 4.
        radial = -1.e3 * (1. - t**2) * np.exp(-0.5 * t**2)
        vertical = -radial + rng.standard_normal(len(t))
    else:
        radial = 1.e3 * rng.standard_normal(4 * 3600)
        vertical = -np.imag(sig.hilbert(radial))
    azimuth = 35.
    stream = sensor_stream(sta, radial * np.cos(baz), radial * np.sin(baz),
                           vertical, azimuth)
    if convention == 3:
        stream.select(component='2')[0].data *= -1
    elif convention == 4:
        stream.select(component='Z')[0].stats.channel = sta.channel + '3'
    original = stream.copy()

    events = []

    def provide_waveforms(obj, **kwargs):
        events.append(obj.meta)
        obj.data = stream
        return True

    monkeypatch.setattr(type(sensor), 'download_data', provide_waveforms)
    script.main(args)
    meta, = events
    phi = meta.phi if method == 'bng' else meta.R1phi
    assert np.all(np.abs((phi - azimuth + 180.) % 360. - 180.) < 2.)
    assert stream == original


@pytest.mark.parametrize('method', ['bng', 'dl'])
def test_coord_system_option(method):
    from orientpy.scripts import bng_calc, dl_calc
    parse = (bng_calc.get_bng_calc_arguments if method == 'bng'
             else dl_calc.get_dl_calc_arguments)
    assert parse([dbfile]).nameconv == 2
    assert parse([dbfile, '--coord-system', '4']).zcomp == '3'
    with pytest.raises(SystemExit):
        parse([dbfile, '--coord-system', '5'])
