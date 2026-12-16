import numpy as np
from importlib.resources import files
from pathlib import Path
import pytest


dbfile = str(files('orientpy') /
                           'examples/data/LOBS3.pkl')


def test_dl_calc_args():
    from orientpy.scripts import dl_calc as dl
    # no stdb
    with pytest.raises(SystemExit):
        dl.get_dl_calc_arguments([])
    # defaults
    args0 = dl.get_dl_calc_arguments([dbfile])
    # keys
    args = dl.get_dl_calc_arguments(
        [dbfile, '--keys', 'LOBS3'])
    # start time
    args = dl.get_dl_calc_arguments(
        [dbfile, '--start', '2014-10-01'])
    with pytest.raises(SystemExit):
        dl.get_dl_calc_arguments([
            dbfile, '--start', 'abcd'])
    # end time
    args = dl.get_dl_calc_arguments([
        dbfile, '--end', '2015-01-01'])
    with pytest.raises(SystemExit):
        dl.get_dl_calc_arguments([
            dbfile, '--end', 'abcd'])
    # user auth.
    args = dl.get_dl_calc_arguments([
        dbfile, '--user-auth', 'bla:bla'])
    with pytest.raises(SystemExit):
        dl.get_dl_calc_arguments([
            dbfile, '--user-auth', 'abcd'])
    # SDS path
    args = dl.get_dl_calc_arguments([
        dbfile, '--SDS-path', 'bla'])
    # dtype
    args = dl.get_dl_calc_arguments([
        dbfile, '--dtype', 'SAC'])
    with pytest.raises(SystemExit):
        dl.get_dl_calc_arguments([
            dbfile, '--dtype', 'bla'])

    return args0


def test_dl_average_args():
    from orientpy.scripts import dl_average as dl
    # no stdb
    with pytest.raises(SystemExit):
        dl.get_dl_average_arguments([])
    # defaults
    args0 = dl.get_dl_average_arguments([dbfile])
    # keys
    args = dl.get_dl_average_arguments(
        [dbfile, '--keys', 'LOBS3'])

    return args0


def test_bng_calc_args():
    from orientpy.scripts import bng_calc as bng
    # no stdb
    with pytest.raises(SystemExit):
        bng.get_bng_calc_arguments([])
    # default
    args0 = bng.get_bng_calc_arguments([dbfile])
    # keys
    args = bng.get_bng_calc_arguments(
        [dbfile, '--keys', 'LOBS3'])
    # start time
    args = bng.get_bng_calc_arguments(
        [dbfile, '--start', '2014-10-01'])
    with pytest.raises(SystemExit):
        bng.get_bng_calc_arguments([
            dbfile, '--start', 'abcd'])
    # end time
    args = bng.get_bng_calc_arguments([
        dbfile, '--end', '2015-01-01'])
    with pytest.raises(SystemExit):
        bng.get_bng_calc_arguments([
            dbfile, '--end', 'abcd'])
    # user auth.
    args = bng.get_bng_calc_arguments([
        dbfile, '--user-auth', 'bla:bla'])
    with pytest.raises(SystemExit):
        bng.get_bng_calc_arguments([
            dbfile, '--user-auth', 'abcd'])
    # SDS path
    args = bng.get_bng_calc_arguments([
        dbfile, '--SDS-path', 'bla'])
    # dtype
    args = bng.get_bng_calc_arguments([
        dbfile, '--dtype', 'SAC'])
    with pytest.raises(SystemExit):
        bng.get_bng_calc_arguments([
            dbfile, '--dtype', 'bla'])
    # bp
    args = bng.get_bng_calc_arguments([
        dbfile, '--bp', '1.,2.'])
    with pytest.raises(SystemExit):
        bng.get_bng_calc_arguments([
            dbfile, '--bp', '1.'])
    # tt
    args = bng.get_bng_calc_arguments([
        dbfile, '--times', '1.,2.'])
    with pytest.raises(SystemExit):
        bng.get_bng_calc_arguments([
            dbfile, '--times', '1.'])

    return args0


def test_bng_average_args():
    from orientpy.scripts import bng_average as bng
    # no stdb
    with pytest.raises(SystemExit):
        bng.get_bng_average_arguments([])
    # defaults
    args0 = bng.get_bng_average_arguments([dbfile])
    # keys
    args = bng.get_bng_average_arguments(
        [dbfile, '--keys', 'LOBS3'])

    return args0
