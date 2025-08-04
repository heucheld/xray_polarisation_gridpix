import h5py

def print_hdf5_structure(name, item):
    if isinstance(item, h5py.Group):
        print(f"Group: {name}")
    elif isinstance(item, h5py.Dataset):
        print(f"Dataset: {name}")

# Open the HDF5 file in 'r' (read) mode
file_path = '/nfs/dust/iaxo/user/heucheld/simulation/GridPix_xray_simulation/run_10/TimePixAnalysis/gridpix_run10_sim_reco.h5'  # Replace with the path to your HDF5 file
try:
    with h5py.File(file_path, 'r') as file:
        file.visititems(print_hdf5_structure)

except FileNotFoundError:
    print(f"The file '{file_path}' does not exist.")
except Exception as e:
    print(f"An error occurred: {str(e)}")
