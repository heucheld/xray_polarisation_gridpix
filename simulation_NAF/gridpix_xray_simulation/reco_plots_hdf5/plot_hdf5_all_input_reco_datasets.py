import h5py
import matplotlib
matplotlib.use('TKAgg') # NAF environment, loading of cvmfs things and MacOS X-Forward makes this neccessary
import matplotlib.pyplot as plt
plt.gca().ticklabel_format(useMathText=True)
import numpy as np
import os

pixel_pitch = 0.055 # pixel pitch in mm

# Open the HDF5 file in 'r' (read) mode
file_path = '/nfs/dust/iaxo/user/heucheld/simulation/GridPix_xray_simulation/run_9/TimePixAnalysis/gridpix_run9_sim_reco.h5'  # Replace with the path to your HDF5 file
output_path = '/afs/desy.de/user/h/heucheld/plots/iaxo/simulation/GridPix_xray_simulation/run_9/post_TimepixAnalysis/'  # Replace with the output path
runnumber = 9 # Hardcoded definition for TimepixAnalysis
plot_names = ["hits", "centerX", "centerY", "totalCharge", "eccentricity", "eventNumber"]
axis_labels = ["Hits", "CenterX []", "CenterY []", "TotalCharge [#e-]", "Eccentricity []", "EventNumber"]

try:
    with h5py.File(file_path, 'r') as file:

        # Access the dataset
        # filename = file.name.replace('.h5', '')
        path_no_suffix = os.path.splitext(file_path)[0]
        filename = path_no_suffix.split('/')[-1]
        print("File: "+str(file_path))
        print("Filename: "+str(filename))
        print("Run number: "+str(runnumber))

        # Get the reco data sets
        # Event variables
        hits = file.get('reconstruction/run_' + str(runnumber) + '/chip_0/hits')[:]
        centerx = file.get('reconstruction/run_' + str(runnumber) + '/chip_0/centerX')[:]
        centery = file.get('reconstruction/run_' + str(runnumber) + '/chip_0/centerY')[:]
        total_charge = file.get('reconstruction/run_' + str(runnumber) + '/chip_0/totalCharge')[:]
        ecc = file.get('reconstruction/run_' + str(runnumber) + '/chip_0/eccentricity')[:]
        eventnumber = file.get('reconstruction/run_' + str(runnumber) + '/chip_0/eventNumber')[:]
        eventnumber_original = file.get('reconstruction/run_' + str(runnumber) + '/eventNumber')[:]
        timestamp = file.get('reconstruction/run_' + str(runnumber) + '/timestamp')[:]

        charge = file.get('reconstruction/run_' + str(runnumber) + '/chip_0/charge')[:]
        posx = file.get('reconstruction/run_' + str(runnumber) + '/chip_0/x')[:]
        posy = file.get('reconstruction/run_' + str(runnumber) + '/chip_0/y')[:]


        # for i in range(len(posy)):
        #     weigthed_sum = 0.0
        #     array_y = posy[i]
        #     array_charged = charge[i]
        #     for j in range(len(array_y)):
        #         weigthed_sum += array_y[j] * array_charged[j]
        #
        #     weighted_average = weigthed_sum / sum(array_charged)
        #     print(pixel_pitch*abs(weighted_average))

        # for i in range(len(posy)):
        #     print((pixel_pitch*sum(posy[i])/len(posy[i]))-centery[i])

        for i in range(len(posx)):
            print((pixel_pitch*(256-(sum(posx[i])/len(posx[i]))))-centerx[i])

        i = 0
        for element in [hits,centerx,centery,total_charge,ecc,eventnumber,eventnumber_original,timestamp,charge,posx,posy]:
            # print(type(element))
            # print(element.shape)
            # print(element)
            # print("\n")

            if i < 6:
                # Create a histogram plot
                plt.figure()
                plt.hist(element, bins=100, color='blue', alpha=0.7)
                plt.xlabel(axis_labels[i], fontsize=12)
                plt.ylabel('# Events', fontsize=12)
                plt.grid(True)
                plt.title('Histogram of ' + plot_names[i])

                # Calculate statistics
                num_entries = len(element)
                mean_value = np.mean(element)
                std_deviation = np.std(element)

                # Create a statistics box
                stats_text = f'Entries: {num_entries}\nMean: {mean_value:.2f}\nStd Dev: {std_deviation:.2f}'
                plt.text(0.78, 0.85, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round'))

                # Modify X-axis to display 10^X
                # ax = plt.gca()
                # ax.ticklabel_format(style='sci', axis='x', scilimits=(0,0))
                # ax.xaxis.get_offset_text().set_fontsize(10)

                # Save the plot as an image
                plt.savefig(output_path+plot_names[i]+".png", dpi=400)
                plt.savefig(output_path+plot_names[i]+".pdf", dpi=400)

            i += 1


except FileNotFoundError:
    print(f"The file '{file_path}' does not exist.")
except Exception as e:
    print(f"An error occurred: {str(e)}")
