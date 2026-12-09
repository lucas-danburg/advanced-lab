import numpy as np
from uncertainties import ufloat
import matplotlib.pyplot as plt

m_bin = ufloat(0.59, 0.002) # kg, bin mass
m_soil = ufloat(1.7, 0.02) - m_bin # kg, soil mass
m_sand = ufloat(3.27, 0.01) - m_bin # kg, sand mass

h_light = 621E-3 # m, height of lamps above sample

fluxplate_depth = 1.5E-2 # m, depth of flux plate

runs = [
    ('data/soil1.csv', 'plots/soil1', m_soil, 1.5E-2),
    #('data/sand1.csv', 'plots/sand1', m_sand, 1.25E-2)
]

for filename, plotdir, mass, depth in runs:
    raw = np.genfromtxt(
        filename,
        delimiter=',',
        names=True,
        dtype=None,
        encoding='utf-8',
    )

    Times = raw['Time_s']

    T_s1 = raw['Temperature_Ch_BP1_C']
    T_s2 = raw['Voltage_Ch_BB_V']
    T_a1 = raw['Temperature_Ch_BP3_C']
    T_a2 = raw['Temperature_Ch_BP4_C']

    RH_1 = raw['Relative_Humidity_Ch_BP3_']
    RH_2 = raw['Relative_Humidity_Ch_BP4_']

    Flux = raw['Voltage_Ch_BA_V']

    In_SW = raw['Voltage_Ch_BD_V']
    Out_SW = raw['Voltage_Ch_BC_V']

    signals = {
        'T_s1': T_s1,
        'T_s2': T_s2,
        'T_a1': T_a1,
        'T_a2': T_a2,
        'RH_1': RH_1,
        'RH_2': RH_2,
        'Flux': Flux,
        'In_SW': In_SW,
        'Out_SW': Out_SW,
    }

    for signal_name, values in signals.items():
        valid = np.isfinite(Times) & np.isfinite(values)
        fig, ax = plt.subplots()
        ax.plot(Times[valid], values[valid], marker='.', markersize=2)
        ax.set_xlabel('Time (s)')
        ax.set_ylabel(signal_name)
        ax.set_title(f'{signal_name} vs. time')
        fig.tight_layout()
        fig.savefig(f'{plotdir}/{signal_name}.png', dpi=300)
        plt.close(fig)
print(T_s1[1:10])

def Rnet():
    def longwave(T_glass,T_a1):
        #down
        R= 8 #Radius of lamp face, cm (8 is a dummy value)
        r= 62.1 #distance from lamp to sand, real measured value 
        eps= 0.84 #esitmated value, Rubin, M. (1985)
        stefan_boltzman = 5.670374419 *(10**-12) #W/ cm^2*K^4
        down_LW = eps*stefan_boltzman*(T_glass**4 - T_a1**4)

        #up
        #stefan_boltzman*
        




def bowen_ratio(T_a1,T_a2,RH_1,RH_2):
    psychometric_const=0.066
    delta_T=T_a1-T_a2
    delta_e=RH_1-RH_2
    bowen=psychometric_const*delta_T/delta_e
    return bowen

#def sensible_latent_flux(bowen):



#def surface_budget(up_sw,down_sw,lamp_V,H,LE,Gflux)





