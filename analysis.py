import numpy as np
from uncertainties import ufloat
import matplotlib.pyplot as plt
from pathlib import Path

m_bin = ufloat(0.59, 0.002) # kg, bin mass
m_soil = ufloat(1.7, 0.02) - m_bin # kg, soil mass
m_sand = ufloat(3.27, 0.01) - m_bin # kg, sand mass

h_light = 621E-3 # m, height of lamps above sample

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
    Plate_voltage = raw['Voltage_Ch_BB_V']
    T_a1 = raw['Temperature_Ch_BP3_C']
    T_a2 = raw['Temperature_Ch_BP4_C']

    RH_1 = raw['Relative_Humidity_Ch_BP3_']
    RH_2 = raw['Relative_Humidity_Ch_BP4_']

    In_SW = raw['Voltage_Ch_BD_V']
    Out_SW = raw['Voltage_Ch_BC_V']

    signals = {
        'T_s1': T_s1,
        'Plate_voltage': Plate_voltage,
        'T_a1': T_a1,
        'T_a2': T_a2,
        'RH_1': RH_1,
        'RH_2': RH_2,
        'In_SW_voltage': In_SW,
        'Out_SW_voltage': Out_SW,
    }

    for signal_name, values in signals.items():
        valid = np.isfinite(Times) & np.isfinite(values)
        fig, ax = plt.subplots()
        if signal_name.startswith(('RH_', 'In_SW_', 'Out_SW_', 'Plate_')):
            opacity = 0.08 if np.count_nonzero(valid) > 10000 else 0.4
            ax.scatter(Times[valid], values[valid], s=2, alpha=opacity,
                       edgecolors='none', rasterized=True)
        else:
            ax.plot(Times[valid], values[valid], linewidth=0.8)
        ax.set_xlabel('Time (s)')
        ax.set_ylabel(signal_name)
        ax.set_title(f'{signal_name} vs. time')
        fig.tight_layout()
        fig.savefig(f'{plotdir}/{signal_name}.png', dpi=300)
        plt.close(fig)

    Path(plotdir, 'Flux_voltage.png').unlink(missing_ok=True)


def Rnet(T_glass,T_a1,T_s1,In_SW,Out_SW):
    
    lamp_K = T_glass + 273.15
    air_K = T_a1 + 273.15
    surface_K = T_s1 + 273.15
    stefan_boltzman = 5.670374419E-8 # W/(m^2 K^4)
    R = 0.08 # m, lamp-face radius
    r = h_light # m, measured lamp height
    view_fraction = R**2 / (R**2 + r**2) 
    lamp_eps = 0.84 # estimated glass emissivity, Rubin (1985)
    surface_eps = 0.865 # sand estimate, Mira et al. (2007)

    down_LW = stefan_boltzman * (
        air_K**4 + view_fraction * lamp_eps * (lamp_K**4 - air_K**4)
    )
    up_LW = surface_eps * stefan_boltzman * surface_K**4 + (1-surface_eps)*down_LW
    net_radiation = (In_SW - Out_SW) + (down_LW - up_LW)
    return net_radiation

def ground_flux(m,depth,T_layer_mean,Times):
    volume = 2 * 0.000946353 # m^3
    rho = m.n / volume # kg/m^3
    Cs_sand = 800 # J/(kg K),  literature estimate
    water_content = 0 # assumed dry; no water heat-capacity contribution
    Cv = rho * Cs_sand # J/(m^3 K), with water_content = 0
    dTdt = np.gradient(T_layer_mean, Times) # K/s
    # With the plate reading excluded, G is the estimated storage above it.
    G = Cv * depth * dTdt # W/m^2, positive downward
    return G, Cv

def bowen_ratio(T_a1,T_a2,RH_1,RH_2):
    psychometric_const=0.066 # kPa/K
 
    e_1 = RH_1/100 * 0.6108*np.exp(17.27*T_a1/(T_a1+237.3)) # kPa
    e_2 = RH_2/100 * 0.6108*np.exp(17.27*T_a2/(T_a2+237.3)) # kPa
    delta_T=T_a1-T_a2
    delta_e=e_1-e_2
    with np.errstate(divide='ignore', invalid='ignore'):
        bowen=psychometric_const*delta_T/delta_e
    return bowen

def sensible_latent_flux(bowen,net_radiation,G):
    with np.errstate(divide='ignore', invalid='ignore'):
        LE=(net_radiation - G) / (1 + bowen)
        H=bowen*LE
    return H, LE

def surface_budget(net_radiation,H,LE,G):
    flux_sum = H + LE + G
    residual = net_radiation - flux_sum
    return flux_sum, residual

def bulb_temperature_for_run(run_times, bulb_times, bulb_temperature):#bulb temp reading was 12 min so need
    #to fit to 20 min

    valid = np.isfinite(bulb_times) & np.isfinite(bulb_temperature)
    source_times = bulb_times[valid]
    source_temperature = bulb_temperature[valid]
    peak_index = np.argmax(source_temperature)
    peak_time = source_times[peak_index]
    warmup_seconds = 20 * 60
    cooldown_seconds = 20 * 60

    
    fitted_times = np.concatenate((
        source_times[:peak_index + 1] - source_times[0],
        [warmup_seconds],
        warmup_seconds + source_times[peak_index + 1:] - peak_time,
    ))
    fitted_temperature = np.concatenate((
        source_temperature[:peak_index + 1],
        [source_temperature[peak_index]],
        source_temperature[peak_index + 1:],
    ))
    fitted = np.interp(run_times - run_times[0], fitted_times,
                       fitted_temperature, left=np.nan, right=np.nan)
    fitted[run_times - run_times[0] > warmup_seconds + cooldown_seconds] = np.nan
    return fitted

for filename, plotdir, mass, depth in runs:
    raw = np.genfromtxt(filename, delimiter=',', names=True, encoding='utf-8')
    model_filename = filename.replace('.csv', '_diffusion.csv')
    modeled = np.genfromtxt(model_filename, delimiter=',', names=True)
    Times = modeled['Time_s']
    T_s1 = modeled['T_surface_C']
    T_plate = modeled['T_plate_C']
    T_layer_mean = modeled['T_layer_mean_C']

    measured_surface = raw['Temperature_Ch_BP1_C']
    measured_times = raw['Time_s']
    surface_rows = np.isfinite(measured_times) & np.isfinite(measured_surface)
    if (not np.array_equal(Times, measured_times[surface_rows])
            or not np.array_equal(T_s1, measured_surface[surface_rows])):
        raise ValueError(f'{model_filename} is out of sync; run diffusion.py first')

   
    