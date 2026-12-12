import numpy as np

# Literature estimates for completely dry material, not measurements of these samples.
# Dry silt loam: Parikh et al. (1979), 0.0022 cm^2/s = 0.22E-6 m^2/s.
# https://doi.org/10.2136/sssaj1979.03615995004300050047x
# Dry sand: approximate value from the dry sand measurements in Table 1.
# https://pmc.ncbi.nlm.nih.gov/articles/PMC11897330/
runs = [
    ('data/soil1.csv', 'data/soil1_diffusion.csv', 1.5E-2, 0.22E-6),
    #('data/sand1.csv', 'data/sand1_diffusion.csv', 1.25E-2, 0.20E-6),
]

for filename, output_filename, plate_depth, diffusivity in runs:
    raw = np.genfromtxt(filename, delimiter=',', names=True, encoding='utf-8')
    Times = raw['Time_s']
    T_surface = raw['Temperature_Ch_BP1_C']

    # The surface thermometer reports less often than the voltage channels.
    valid = np.isfinite(Times) & np.isfinite(T_surface)
    Times = Times[valid]
    T_surface = T_surface[valid]
    if len(Times) < 2 or np.any(np.diff(Times) <= 0):
        raise ValueError(f'{filename}: surface times must increase and have two readings')


    plate_index = 10
    grid_spacing = plate_depth / plate_index
    bottom_index = 5 * plate_index
    temperature = np.full(bottom_index + 1, T_surface[0])
    T_plate = np.full(len(Times), np.nan)
    T_layer_mean = np.full(len(Times), np.nan)

    for index in range(len(Times)):
        if index > 0:
            elapsed_time = Times[index] - Times[index - 1]
            # Small steps keep this explicit heat-equation calculation stable.
            max_step = grid_spacing**2 / (2 * diffusivity)
            steps = int(np.ceil(elapsed_time / max_step))
            step_time = elapsed_time / steps

            for step in range(steps):
                next_temperature = temperature.copy()
                next_temperature[1:-1] = temperature[1:-1] + (
                    diffusivity * step_time / grid_spacing**2
                    * (temperature[2:] - 2 * temperature[1:-1] + temperature[:-2])
                )
                # Assume no heat crosses the bottom of the modeled layer.
                next_temperature[-1] = temperature[-1] + (
                    2 * diffusivity * step_time / grid_spacing**2
                    * (temperature[-2] - temperature[-1])
                )
                fraction = (step + 1) / steps
                next_temperature[0] = (
                    T_surface[index - 1]
                    + fraction * (T_surface[index] - T_surface[index - 1])
                )
                temperature = next_temperature

        T_plate[index] = temperature[plate_index]
        # Integrate all temperatures between the surface and plate. This is
        # the mean needed for heat stored above the buried flux plate.
        T_layer_mean[index] = np.trapz(
            temperature[:plate_index + 1], dx=grid_spacing
        ) / plate_depth

    output = np.column_stack((Times, T_surface, T_plate, T_layer_mean))
    np.savetxt(
        output_filename, output, delimiter=',', comments='',
        header='Time_s,T_surface_C,T_plate_C,T_layer_mean_C',
    )
