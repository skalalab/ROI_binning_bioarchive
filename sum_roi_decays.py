from pathlib import Path

import matplotlib.pylab as plt
import matplotlib as mpl
mpl.rcParams['figure.dpi'] = 300

import tifffile

from natsort import natsorted
from cell_analysis_tools.visualization import compare_images
from cell_analysis_tools.io import load_image

from read_bruker_sdt import read_sdt150
import os

import numpy as np
import re

from tqdm import tqdm

import subprocess
#%%

debug = False


# path_sdts = Path(r"E:\Analysis\2P_Fitting_PIXELvsROIvsCASPI\TSeries-07182019-0742-004\WLS\ROI\Summed1secSDTs")
# path_sdts = Path(r"D:\Analysis\2024_11_08_Neutrophil_PMA_1sec\PMA_dish1_sticky_FOV5-005-1")
# path_sdts = Path(r"D:\Analysis\2025_02_04_PANC-1_mosaic\TSeries-02042025-1mW_54Pocks_15frames_5x5-004\summed")
# path_sdts = Path(r"D:\Analysis\2025_07_11_HeLa_QPI_20x_60x\AtlasOverview-07112025-1138-1sec-005\test")
# path_sdts = Path(r"D:\Analysis\2024_11_08_Neutrophil_PMA_1sec\0-TrackMate\PMA_dish1_sticky_FOV5-005-1")

HERE = Path().absolute().resolve()
path_sdts = HERE / "example_data"


# path_input = path_sdts / "Original"
path_input = path_sdts
path_output = path_sdts / "ROI_summed"
path_output.mkdir(exist_ok=True)
# generate a list of folders to process

list_path_sdts = [sdt for sdt in natsorted(path_input.rglob("*.sdt")) if sdt.is_file()]

# list_masks_files = [str(p) for p in natsorted(path_input.glob("*.tiff"))]
list_masks_files = [str(masktiff) for masktiff in natsorted(path_input.rglob("*.tif*")) if masktiff.is_file()]

# iterate throught the SDT files
for idx, path_sdt in tqdm(enumerate(list_path_sdts[:])):
    pass
    
    # Find mask
    base_name = path_sdt.stem
    
    try:
        # path_mask = list(filter(re.compile(f".*{base_name}.*").search, list_masks_files))[0]
        path_mask = list(filter(re.compile(f".*{base_name}.*mask.*").search, list_masks_files))[0]
        # path_mask = list(filter(re.compile(f".*{base_name}.*MitoMask.*").search, list_masks_files))[0]
        # path_mask = list(filter(re.compile(f".*{base_name}.*cellpose.*").search, list_masks_files))[0]
        # path_mask = list(filter(re.compile(f".*{base_name}.*m_root*.*").search, list_masks_files))[0]
        # path_mito_mask = list(filter(re.compile(f".*{base_name}.*MitoMask.*").search, list_masks_files))[0]
    except IndexError:
        print(f"Mask not found for : {path_sdt.name}")
        continue

    # if not Path(path_mask).exists():
    #     print(f"Mask not found for : {path_sdt.name}")
    #     continue
        
    # load mask
    labels = load_image(Path(path_mask));
   
    
    ############## Bruker code to load SDTs
    im = read_sdt150(path_sdt)    
    # if len(im.shape)==4:  # if SDT is multichannel
        # im = im[1,:,:,:]  #  Ch1=0, Ch2=1, Ch3=2
    if len(im.shape)==3:  # if SDT is single-channel
        im = im[np.newaxis, :]
    
    ############## Strip the header from the original SDT
    args = ["SDTZip.exe", "-uz", str(path_sdt)]
    subprocess.run(args)
    
    # path_uncompressed_file = path_sdt.parent / path_sdt.name.replace(".", ".uncompressed.")
    path_uncompressed_file = path_sdt.parent / (path_sdt.name.rsplit(".", 1)[0] + ".uncompressed." + path_sdt.name.rsplit(".", 1)[1])
    while not path_uncompressed_file.exists():
        pass # wait while file is being created
    
    with open(path_uncompressed_file,'rb') as fid:
        # print(np.size(fid.read()))
        # binary_sdt = np.fromstring(fid.read(), np.uint16) 
        # binary_sdt = np.fromstring(fid.read(2*512*512*256+378), np.uint16) 
        binary_sdt = np.fromfile(fid, dtype=np.uint16)
    
    if not isinstance(im, np.ndarray):
        binary_data = im.to_numpy().astype(np.uint16)
    else:
        binary_data = im.astype(np.uint16)
    
    ####################
    header_ = binary_sdt[0:np.size(binary_sdt)-np.size(binary_data)].tobytes()
    
    # # path_header = path_sdts.absolute() / "header.dat"
    # # path_header = path_sdts.absolute() / "header_512_Swabian.dat"
    # path_header = path_sdts.absolute() / "header_Swabian_512_3ch.dat"
    # # path_header = path_sdts.absolute() / "Swabian_512_10bit_WIMR.dat"
    # with open(path_header,'rb') as fid:
    #     header_ = fid.read() # prebuilt header_file for all 256x256 files
    ####################
    
    os.remove(path_uncompressed_file)
    ##############
    
    # if debug:
        # compare_images('sdt', im[0,:].sum(axis=2), "mask", labels)
    
    # compare_images('sdt', im[0,:].sum(axis=2), "mask", labels)
    compare_images('sdt', im[-1,:].sum(axis=2), "mask", labels)    # last channel (usually NADH)
    
    # placeholder array - start with 'float64' to avoid overflow. later convert to 'uint16'.
    sdt_decay_summed = (np.zeros_like(im)).astype(np.float64) 

    # iterate through labels
    list_labels = [l for l in np.unique(labels) if l != 0]
    for label in list_labels:
        pass
        mask_label = labels == label 
        # mask_label = (labels == label) & (mito_mask == 1)
        
        # decay_roi = im * mask_label[...,np.newaxis] # mask decays
        decay_roi = im * mask_label[np.newaxis, ..., np.newaxis] # mask decays
        
        # decay_summed = decay_roi.sum(axis=(0,1)) 
        decay_summed = decay_roi.sum(axis=(1,2)) 
        
        if debug:

            fig, ax = plt.subplots(1,2, figsize=(10,5))
            fig.suptitle(f"{path_sdt.name} | label: {label}")
            # ax[0].imshow(decay_roi.sum(axis=2))
            ax[0].imshow(decay_roi[-1,:].sum(axis=2))
            ax[0].set_aspect('equal')
            ax[1].plot(decay_summed[-1,:])
            plt.show()
            # ax[1].set_aspect('equal')

            # plt.title(f"{path_sdt.name} | label: {label}")
            # plt.imshow(decay_roi.sum(axis=2))
            # plt.show()
            
            # plt.title(f"label: {label}")
            # plt.plot(decay_summed)
            # plt.show()
        
        # sdt_decay_summed[mask_label] = decay_summed[np.newaxis, np.newaxis,:]
        sdt_decay_summed = sdt_decay_summed.transpose(1, 2, 3, 0)
        decay_summed = decay_summed.transpose(1, 0)
        sdt_decay_summed[mask_label] = decay_summed[np.newaxis, np.newaxis,:]
        sdt_decay_summed = sdt_decay_summed.transpose(3, 0, 1, 2)
        
       
    
    bincount_max = np.max(sdt_decay_summed);
    #### if using SPCImage 8.0 or older, use 256, otherwise use 65000
    # if bincount_max>256:  # if using SPCImage 8.0 or older, scale everything down to 8-bit integer
    #     sdt_decay_summed = (np.round(sdt_decay_summed * (256/bincount_max))).astype(np.uint16)
    # else:
    #     sdt_decay_summed = sdt_decay_summed.astype(np.uint16)
    ####
    if bincount_max>65000:  # if peak count overflows the 16-bit variable, scale everything down
        sdt_decay_summed = (np.round(sdt_decay_summed * (65000/bincount_max))).astype(np.uint16)
    else:
        sdt_decay_summed = sdt_decay_summed.astype(np.uint16)
    
    
    print(path_output / f"{path_sdt.stem}_summed.sdt")
    num_ch, width, _, _ = im.shape
    path_file = path_output.absolute() / f"{path_sdt.stem}_summed.sdt" 
    # combine header and data
    complete_binary_data = header_ + sdt_decay_summed.tobytes()
    
    with open(path_file,'wb') as fid:
        fid.write(complete_binary_data)   

    #### Write header to disk
    with open(path_output.absolute() / f"{path_sdt.stem}_header.dat" ,'wb') as fid:
        fid.write(header_)  
    
    #### COMPRESS FILES
    args = ["SDTZip.exe", "-z", str(path_file)]
    subprocess.run(args)
    
    # path_compressed_file = path_file.parent / path_file.name.replace(".", ".compressed.")
    path_compressed_file = path_file.parent / (path_file.name.rsplit(".", 1)[0] + ".compressed." + path_file.name.rsplit(".", 1)[1])
    while not path_compressed_file.exists():
        pass # wait while file is being created
    
    # remove uncompressed file
    os.remove(path_file)
    
    # rename compressed file to uncompressed file
    os.rename(path_compressed_file, path_file)
    
            
     
