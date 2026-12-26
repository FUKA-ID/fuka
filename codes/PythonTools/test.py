#!/usr/bin/python3
import numpy as np, pickle, sys, matplotlib as mpl, pickle, os
import matplotlib.pyplot as plt, matplotlib.colors as colors
from matplotlib import ticker, cm

pyFUKA_libspath = os.getenv('HOME_KADATH')+'/codes/PythonTools/lib/'
sys.path.append(pyFUKA_libspath)
from fuka_plot_tools.setup_utils import get_reader
def test_bns():
  from fukaID_readers.bns import bns_reader

  bns = bns_reader('Example_id/BNS_TOTAL.togashi.30.6.0.0.2.8.q1.r09.dat')
  return bns

def test_bhns():
  from fukaID_readers.bhns import bhns_reader

  bhns = bhns_reader('Example_id/BHNS_ECC_RED.togashi.35.0.6.0.52.3.6.q0.487603.o0.00807091.a-3.72074e-05.r11.dat')
  return bhns

def test_bbh():
  from fukaID_readers.bbh import bbh_reader

  bbh = bbh_reader('Example_id/BBH_TOTAL_BC.10.0.0.1.q1.r09.dat')
  return bbh

def test_bh():
  from fukaID_readers.bh import bh_reader

  bh = bh_reader('Example_id/BH_TOTAL_BC.0.5.0.s0.r09.dat')
  return bh

def test_ns():
  from fukaID_readers.ns import ns_reader

  ns = ns_reader('Example_id/NS_UNIFORM_ROT.togashi.madm.2.23.chi.-0.4.s0.r11.dat')
  return ns

def test_ns_iso_diffrot():
  return get_reader('Example_id/NS_ISO_DIFF_ROT.dd2.keh.madm.2.2.Ar.1.Rr.0.25.0.0566034.s0.r13.dat',
                    ns_iso_diffrot=True)

def test_ns_diffrot():
  return get_reader('Example_id/NS_DIFF_ROT.dd2.keh.madm.2.2.Ar.1.Rr.0.25.s0.r13.dat', ns_diffrot=True)
