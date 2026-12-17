import pandas as pd
import matplotlib.pyplot as plt

def plot_chemical_kinetics(file_paths, simulation_names):
    # Define a dictionary for LaTeX formatted chemical species names
    species_latex = {
        'O3': 'O$_3$',
        'HO2': 'HO$_2$',
        'H2O': 'H$_2$O',
        'CH4': 'CH$_4$',
        'NO': 'NO',
        'NO2': 'NO$_2$',
        'NO3': 'NO$_3$',
        'Isoprene': 'Isoprene',
        'OH': 'OH'
    }

    # Load all data files
    data_list = []
    for file_path in file_paths:
        data = pd.read_csv(file_path, delim_whitespace=True)
        data['time'] = data['time'] / 3600.0  # Convert time from seconds to hours
        data_list.append(data)

    # Plot each chemical species as a function of time
    num_species = data_list[0].shape[1] - 1  # exclude the 'time' column
    species_columns = data_list[0].columns[1:]

    # Calculate number of rows needed for two columns
    num_rows = (num_species + 1) // 2

    fig, axs = plt.subplots(num_rows, 2, figsize=(14, 4*num_rows), sharex=True)

    for i, species in enumerate(species_columns):
        row = i // 2
        col = i % 2
        for j, data in enumerate(data_list):
            label = simulation_names[j]
            linestyle = '--' if j % 2 == 1 else '-'
            axs[row, col].plot(data['time'], data[species], label=label, linestyle=linestyle)
        species_name = species_latex.get(species, species)  # Get LaTeX name or default to the species name
        axs[row, col].text(0.95, 0.95, species_name, transform=axs[row, col].transAxes,
                           fontsize=12, verticalalignment='top', horizontalalignment='right',
                           bbox=dict(facecolor='white', edgecolor='none', alpha=0.8))  # Add white background box
        axs[row, col].set_ylabel('Concentration')
        axs[row, col].grid(True)
        axs[row, col].set_xlim(left=0)  # Ensure the time axis starts from 0

    # Set the x-axis label for the bottom plots in each column
    for col in range(2):
        axs[-1, col].set_xlabel('Time (hours)')
        axs[-1, col].tick_params(axis='x', which='both', labelbottom=True)
    
    # Set the x-axis tick step size to 2 hours
    for ax in axs.flatten():
        ax.set_xticks(range(0, int(data_list[0]['time'].max()) + 1, 2))

    # Hide any empty subplots
    if num_species % 2 != 0:
        fig.delaxes(axs[-1, -1])

    plt.tight_layout()
# Adjust the legend to align the labels
    #handles, labels = axs[0, 0].get_legend_handles_labels()
    #fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5, 1.05), ncol=len(simulation_names), fancybox=True, shadow=True)
    plt.legend(loc='upper left', bbox_to_anchor=(0, 1))
    plt.show()


if __name__ == '__main__':
    # Hardcoded file paths and simulation names
    file_paths = [
        'mixrat.dat',
         '../MAGRITTEv1.1_with_full_Inline/mixrat.dat'
        # Add more file paths as needed
    ]
    
    simulation_names = [
        'MCM',
        'LIM'
        # Add more simulation names as needed
    ]

    # Ensure the number of file paths and simulation names match
    assert len(file_paths) == len(simulation_names), "Number of file paths and simulation names must match"
    
    plot_chemical_kinetics(file_paths, simulation_names)


