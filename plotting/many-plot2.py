import matplotlib.pyplot as plt
import numpy as np


def load_mixrat_file(file_path):
    with open(file_path, "r", encoding="ascii") as f:
        header = f.readline().split()

    data = np.genfromtxt(file_path, names=True)
    return header, data

def resolve_species_name(data, species_name, aliases=None):
    field_names = data.dtype.names or ()
    if species_name in field_names:
        return species_name

    for alias in (aliases or {}).get(species_name, ()):
        if alias in field_names:
            return alias

    return None


def plot_chemical_kinetics(file_paths, simulation_names, species_latex, species_aliases=None):
    # Load all data files
    data_list = []
    for file_path in file_paths:
        header, data = load_mixrat_file(file_path)
        data_list.append((header, data))

    # Filter columns based on species_latex keys
    filtered_species = list(species_latex.keys())

    # Plot each chemical species as a function of time
    num_species = len(filtered_species)
    
    # Calculate number of rows needed for two columns
    num_rows = (num_species + 1) // 2

    fig, axs = plt.subplots(num_rows, 2, figsize=(14, 4*num_rows), sharex=True)
    axs = np.atleast_2d(axs)

    for i, species in enumerate(filtered_species):
        row = i // 2
        col = i % 2
        plotted = False
        for j, (_, data) in enumerate(data_list):
            species_field = resolve_species_name(data, species, species_aliases)
            if species_field is None:
                continue
            label = simulation_names[j]
            linestyle = '--' if j % 2 == 1 else '-'
            axs[row, col].plot(data['time'], data[species_field], label=label, linestyle=linestyle)
            plotted = True
        species_name = species_latex[species]  # Get LaTeX name from dictionary
        axs[row, col].text(0.95, 0.95, species_name, transform=axs[row, col].transAxes,
                           fontsize=12, verticalalignment='top', horizontalalignment='right',
                           bbox=dict(facecolor='white', edgecolor='none', alpha=0.8))  # Add white background box
        axs[row, col].set_ylabel('Concentration')
        axs[row, col].grid(True, which='both', linestyle='--', linewidth=0.5, alpha=0.7)  # Customize grid appearance
        axs[row, col].set_xlim(left=0)  # Ensure the time axis starts from 0
        if not plotted:
            axs[row, col].text(0.5, 0.5, 'Species not found', transform=axs[row, col].transAxes,
                               fontsize=11, verticalalignment='center', horizontalalignment='center')

    # Set the x-axis label for the bottom plots in each column
    for col in range(2):
        if num_species % 2 == 0 or col == 0:
            axs[-1, col].set_xlabel('Time (s)')
        else:
            axs[-1, col-1].set_xlabel('Time (s)')
        axs[-1, col].tick_params(axis='x', which='both', labelbottom=True)
    
    # Set the x-axis tick step size to 2 hours
    for ax in axs.flatten():
        ax.tick_params(axis='x', which='both', labelbottom=True)

    # Hide any empty subplots
    if num_species % 2 != 0:
        fig.delaxes(axs[-1, -1])

    plt.tight_layout()
    handles, labels = axs[0, 0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc='upper left', bbox_to_anchor=(0.02, 0.98))
    plt.show()

if __name__ == '__main__':

    file_paths = [
        'mixrat.dat',
        # Add more file paths as needed
    ]

    simulation_names = [
        'MAGERITTE'
        # Add more simulation names as needed
    ]

    # Define the LaTeX formatted chemical species names
    species_latex = {
        'HO2': 'HO$_2$',
        'Isoprene': 'Isoprene',
        'HPALD1': 'HPALD1',
        'OH': 'OH',
        'HPALD2': 'HPALD2'
        # Add more species as needed
    }

    species_aliases = {
        'Isoprene': ('C5H8',),
        'HPALD1': ('C5HPALD1',),
        'HPALD2': ('C5HPALD2',),
    }

    # Ensure the number of file paths and simulation names match
    assert len(file_paths) == len(simulation_names), "Number of file paths and simulation names must match"
    
    plot_chemical_kinetics(file_paths, simulation_names, species_latex, species_aliases)
