import numpy as np
from uncertainties import ufloat
import matplotlib.pyplot as plt

m_bin = ufloat(0.59, 0.002) # kg, bin mass
m_soil = ufloat(1.7, 0.02) - m_bin # kg, soil mass
m_sand = ufloat(3.27, 0.01) - m_bin # kg, sand mass

h_light = 621E-3 # m, height of lamps above sample

fluxplate_depth = 1.5E-2 # m, depth of flux plate

# importing runs
soil1 = np.genfromtxt('FILENAME', delimiter = ',', skip_header = 4, names = True, dtype = None, encoding = 'utf-8')

Times = raw['Time_s']

T_s1 = raw['Temp_Probe_Surface']
T_s2 = raw['Plate_temperature']

T_a1 = raw['Air_temperature_top']
T_a2 = raw['Air_temperature_bottom']

RH_1 = raw['RH_top']
RH_2 = raw['RH_bottom']

Flux = raw['Heat_flux']

In_SW = raw['Downwelling_SW']
Out_SW = raw['Upwelling_SW']