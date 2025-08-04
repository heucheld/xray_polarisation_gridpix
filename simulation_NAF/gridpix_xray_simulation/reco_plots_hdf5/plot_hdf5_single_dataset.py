import h5py
import matplotlib
matplotlib.use('TKAgg') # NAF environment, loading of cvmfs things and MacOS X-Forward makes this neccessary
import matplotlib.pyplot as plt
plt.gca().ticklabel_format(useMathText=True)
import numpy as np


# Open the HDF5 file in 'r' (read) mode
file_path = '/nfs/dust/iaxo/user/heucheld/simulation/GridPix_xray_simulation/test_markus_settings/gridpix_xray_markus_settings_reco.h5'  # Replace with the path to your HDF5 file
dataset_name = 'reconstruction/run_1/chip_0/totalCharge'  # Replace with the dataset name you want to plot
output_path = '/afs/desy.de/user/h/heucheld/plots/iaxo/simulation/GridPix_xray_simulation/test_markus_settings/polarisation_analysis/'  # Replace with the output path
output_file ='totalCharge.png'

try:
    with h5py.File(file_path, 'r') as file:
        # Access the dataset
        dataset = file[dataset_name]

        # Extract the data from the dataset
        data = dataset[:]

        # Create a histogram plot
        plt.hist(data, bins=50)
        plt.xlabel('Total Charge [#e-]', fontsize=12)
        plt.ylabel('# Events', fontsize=12)
        plt.title('Histogram of ' + dataset_name)

        # Calculate statistics
        num_entries = len(data)
        mean_value = np.mean(data)
        std_deviation = np.std(data)

        # Create a statistics box
        stats_text = f'Entries: {num_entries}\nMean: {mean_value:.2f}\nStd Dev: {std_deviation:.2f}'
        plt.text(0.8, 0.85, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round'))

        # Modify X-axis to display 10^X
        ax = plt.gca()
        ax.ticklabel_format(style='sci', axis='x', scilimits=(0,0))
        # ax.xaxis.get_offset_text().set_fontsize(10)

        # Save the plot as an image
        plt.savefig(output_path+output_file)
        plt.show()

except FileNotFoundError:
    print(f"The file '{file_path}' does not exist.")
except Exception as e:
    print(f"An error occurred: {str(e)}")
