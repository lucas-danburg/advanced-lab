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


def Rnet(T_glass,T_a1,In_SW,Out_SW):
    def longwave(T_glass,T_a1):
        #down
        R= 0.08 #Radius of lamp face, m (8 is a dummy value)
        r= 0.621 #distance from lamp to sand, real measured value 
        eps= 0.84 #esitmated value, Rubin, M. (1985)
        stefan_boltzman = 5.670374419E-8 #W/ m^2*K^4
        down_LW = eps*stefan_boltzman*(T_glass**4 - T_a1**4)

        #up
        
        eps = 0.865 #SAND VALUE: Mira, M., Valor, E., Boluda, R., Caselles, V., & Coll, C. (2007)
        up_LW=eps*stefan_boltzman*(T_s1**4) + (1-eps)*down_LW
        return down_LW, up_LW
    down_LW, up_LW = longwave(T_glass,T_a1)
    net_radiation= (down_LW  - up_LW) + (In_SW - Out_SW) # sign convention is positive going into the sand
    return net_radiation

    
    

def ground_flux(m,T_s1,T_s2,Times,Flux):
    delta_z=[2.5,1.5,1]#Lucas can you update the last value with the value for run 3, I dont have it
    T_avg= (T_s1 + T_s2) /2
    dTdt=np.full(len(T_avg)-1,np.nan)
    for idx,t in enumerate(Times):
        dT=T_avg[idx+1]-T_avg[idx]
        dt=Times[idx+1] - t
        dTdt[idx]=dT/dt
    rho= m*(2*0.000946353) #kg/ m^3
    Cs_sand= 800 #J/kg*C approximation
    Cv= rho*Cs_sand
    G = Cv*delta_z*dTdt + Flux
    return G

def bowen_ratio(T_a1,T_a2,RH_1,RH_2):
    psychometric_const=0.066
    delta_T=T_a1-T_a2
    delta_e=RH_1-RH_2
    bowen=psychometric_const*delta_T/delta_e
    return bowen

def sensible_latent_flux(bowen,net_radiation,G):

    H=bowen*(net_radiation - G) / (1 + bowen)
    LE=H/bowen
    return LE, H

def surface_budget(Rnet,H,LE,G):
    residual = Rnet - H - LE - G
    error=residual/(Rnet - G) #Relative Energy Balance Closure Error
    return residual, error







net_radiation = Rnet(T_glass,T_a1,In_SW,Out_SW)

G=ground_flux(m,T_s1,T_s2,Times,Flux)
bowen=bowen_ratio(T_a1,T_a2,RH_1,RH_2)
H,LE =sensible_latent_flux(bowen,net_radiation,G)
residual, error =surface_budget(Rnet,H,LE,G)