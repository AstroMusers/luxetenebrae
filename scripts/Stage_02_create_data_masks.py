#### PARENT SCRIPT: tertius_masking_020525
#----> this version, instead of the systems just before the first and last mass transfer (MT) event, marks MT events in which StellarType1 or StellarType2
#      and gets the system parameters before and after each event. CAUTION: since each transition event for the system is stored as another (with the same seed number)
#      seed, arrays will be larger than actual system number.
import os, sys
import numpy as np               # for handling arrays
import numpy.ma as ma
import pandas as pd
import h5py as h5                # for reading the COMPAS data
import time as t                      # for finding computation time
from datetime import datetime
import matplotlib.pyplot as plt  # for plotting
import matplotlib
from src.Utils import calculations as calc      # functions from calculations.py
from src.Utils import utils as utils
from astropy.io import fits
from astropy import units as u
from astropy import constants as const
from src.Processing.mask_tables import build_mask_hdus
import logging
import datetime as dt

def create_data_masks(mode):
    """Create data masks for heatmaps."""

    now = dt.datetime.now()
    # Choose the mode to process

    # Import COMPAS specific scripts
    compasRootDir = os.environ['COMPAS_ROOT_DIR']
    sys.path.append(compasRootDir + '/postProcessing/PythonScripts')
    print("COMPAS_ROOT_DIR:", compasRootDir)
    print(sys.path)


    pathToFiles = os.path.join(compasRootDir, "luxetenebrae/files", mode)
    pathToLogs = os.path.join(compasRootDir, "luxetenebrae/logs", mode)
    # Create output directory if it doesn't exist
    os.makedirs(pathToFiles, exist_ok=True)
    os.makedirs(pathToLogs, exist_ok=True)

    # Get the script name
    script_name = os.path.basename(__file__)
    # Configure logging
    log_filename = f"{pathToLogs}/{script_name}_{now.strftime('%m.%d')}_{now.strftime('%H%M')}.log"
    os.makedirs(os.path.dirname(log_filename), exist_ok=True)
    logging.basicConfig(filename=log_filename, level=logging.INFO, 
                        format='%(asctime)s - %(levelname)s - %(message)s')

    # Redirect stdout and stderr to the log file
    sys.stdout = utils.StreamToLogger(logging.getLogger('STDOUT'), logging.INFO)
    sys.stderr = utils.StreamToLogger(logging.getLogger('STDERR'), logging.ERROR)
    # Log the start of the script with the script name
    logging.info(f'Script {script_name} started')

    # Displays Time
    s = dt.datetime.now()
    starttime = t.ctime(t.time())
    start = t.process_time()
    start_time = utils.processing_time_label(s)
    print("Start time :", start_time)
    # Choose an output hdf5 file to work with

    fit_filename = pathToFiles + "/stage_02_output.fits"
    hdu_pr = fits.PrimaryHDU()
    hdu_pr.writeto(fit_filename, overwrite=True)
    hdu = fits.open(fit_filename, mode='update')

    fits_data = pathToFiles + '/stage_01_output.fits'
    with fits.open(fits_data) as hdul:
        hdul.info()
        SP = hdul[1].data
        MT = hdul[2].data
        CE = hdul[3].data


    # for file in files:
    #     print("file :", file)
    #     for var in filenames:
    #         print("var :", var)
    #         print("if check :" , arrays_to_save[np.where(np.asarray(filenames) == var)[0][0]])
    #         if var in file and len(arrays_to_save[np.where(np.asarray(filenames) == var)[0][0]]) == 0 :
    #             index = np.where(np.asarray(filenames) == var)[0][0]
    #             arrays_to_save[np.where(np.asarray(filenames) == var)[0][0]] = 1

    #     print(pathToData  + file)
    #     data = np.loadtxt(pathToData  + file)
    #     print("index: ", index)
    #     print("File name: ", file, " Variable name: ", filenames[index])
    #     if len(data) != 0:
    #         print("data reached.")
    #     print("len: ", len(data))
    #     print("df col name:", filenames[index])   

    #     if index == 0:
    #         lenSP = len(data)
    #     if index == 1:
    #         lenMT = len(data)
    #     if index == 2:
    #         lenCE = len(data_CE)

    #     if len(data) == lenSP:

    #         SPdf[filenames[index]] = data
    #         print(SPdf[filenames[index]] .isnull().sum(), SPdf[filenames[index]] .max())
    #         print("SUCCESS (SP)")
    #         i = i+1

    #     if len(data) == lenMT:

    #         MTdf[filenames[index]] = data
    #         print(MTdf[filenames[index]].isnull().sum(), MTdf[filenames[index]].max())
    #         print("SUCCESS (MT)")
    #         i = i+1

    #     if len(data) == lenCE:

    #         CEdf[filenames[index]] = data
    #         print(CEdf[filenames[index]].isnull().sum(), CEdf[filenames[index]].max())
    #         print("SUCCESS (CE)")
    #         i = i+1


    # Chooses first MT events.
    MASKFIRSTMT = (MT['EVENTSMT'] == 1)

    # Chooses last MT events.
    MASKLASTMT = utils.find_last_mt(MT['MTs'])

    # Chooses MT events where stellar type changes.
    MASKTYPECHANGE1, MASKTYPECHANGE2 = utils.type_change_MT(MT['STELLARTYPEPREMT1'],MT['STELLARTYPEPSTMT1'],MT['STELLARTYPEPREMT2'], MT['STELLARTYPEPSTMT2'], start_time)


    ORBITALPERIODSP = calc.orbital_period(SP['MASSZAMSSP1'], SP['MASSZAMSSP2'], SP['SEMIMAJORAXISZAMSSP'])
    ORBITALPERIODPREMT = calc.orbital_period(MT['MASSPREMT1'], MT['MASSPREMT2'], MT['SEMIMAJORAXISPREMT'])
    ORBITALPERIODPSTMT = calc.orbital_period(MT['MASSPSTMT1'], MT['MASSPSTMT2'], MT['SEMIMAJORAXISPSTMT'])
    print(np.shape(ORBITALPERIODPREMT))

    COSIPREMT = calc.orbital_inclination(MT['RADIUSPREMT1'], MT['RADIUSPREMT2'], MT['SEMIMAJORAXISPREMT'])
    COSIPSTMT = calc.orbital_inclination(MT['RADIUSPSTMT1'], MT['RADIUSPSTMT2'], MT['SEMIMAJORAXISPSTMT'])
    print(np.shape(COSIPREMT))
    MASKPREMTSEARCHABILITY = calc.searchability(COSIPREMT)
    MASKPSTMTSEARCHABILITY = calc.searchability(COSIPSTMT)

    print(MASKPREMTSEARCHABILITY)
    print(np.shape(MASKPREMTSEARCHABILITY))
    # i = np.random.uniform(0,180,len(MTs))



    ## may add eccentricity later on
    CEAFTERMT = MT['CEAFTERMT']

    MASKSPBH1, MASKSPBH2 = calc.single_black_hole_masks(SP['STELLARTYPESP1'], SP['STELLARTYPESP2'])
    MASKPREMTBH1, MASKPREMTBH2 = calc.single_black_hole_masks(MT['STELLARTYPEPREMT1'], MT['STELLARTYPEPREMT2'])
    MASKPSTMTBH1, MASKPSTMTBH2 = calc.single_black_hole_masks(MT['STELLARTYPEPSTMT1'], MT['STELLARTYPEPSTMT2'])

    MASKSPunb = (SP['EVOLUTIONSTATSP'] == 14)
    MASKSPdco = (SP['EVOLUTIONSTATSP'] == 11)
    MASKSPmrgr = (SP['EVOLUTIONSTATSP'] == 9) 

    MASKMTinSP =  np.isin(SP['SPs'], MT['MTs'])

    MASKPREMTnonBH, MASKPREMTBHNS1, MASKPREMTBHNS2, MASKPREMTBHMS1, MASKPREMTBHMS2 = calc.binary_stellar_type_masks(
        MT['STELLARTYPEPREMT1'], MT['STELLARTYPEPREMT2'])
    MASKPSTMTnonBH, MASKPSTMTBHNS1, MASKPSTMTBHNS2, MASKPSTMTBHMS1, MASKPSTMTBHMS2 = calc.binary_stellar_type_masks(
        MT['STELLARTYPEPSTMT1'], MT['STELLARTYPEPSTMT2'])


    (MASKPREMTSEMAJ, MASKPSTMTSEMAJ, MASKPREMTORBPER, MASKPSTMTORBPER,
     MASKPREMTSEMAJ_masuda, MASKPSTMTSEMAJ_masuda, MASKPREMTORBPER_masuda,
     MASKPSTMTORBPER_masuda) = calc.transfer_orbit_masks(
        MT['SEMIMAJORAXISPREMT'], MT['SEMIMAJORAXISPSTMT'], ORBITALPERIODPREMT, ORBITALPERIODPSTMT)

    MASKPREMTnegCE, MASKPREMTposCE, MASKPSTMTnegCE, MASKPSTMTposCE = calc.mass_transfer_ce_masks(
        MT['MTs'], MASKFIRSTMT, MASKLASTMT, CE['CEs'])
    # print('maskpremtnegce, posce, pstnegce, pstposce ', len(MASKPREMTnegCE),len(MASKPREMTposCE),len(MASKPSTMTnegCE),len(MASKPSTMTposCE))

    # arrays_to_save = [MASKPREMTBH1,MASKPREMTBH2,MASKPREMTBHNS1,MASKPREMTBHNS2,
    #                 MASKPREMTnonBH, MASKPREMTSEMAJ, MASKPREMTnegCE, MASKPREMTposCE,MASKFIRSTMT,
    #                 MASKPSTMTBH1,MASKPSTMTBH2,MASKPSTMTBHNS1,MASKPSTMTBHNS2, MASKPSTMTnonBH, MASKPSTMTSEMAJ,
    #                 MASKPSTMTnegCE, MASKPSTMTposCE, MASKLASTMT, MASKTYPECHANGE1, MASKTYPECHANGE2,
    #                 ORBITALPERIODPREMT,ORBITALPERIODPSTMT, MASKPREMTORBPER, COSIPREMT,MASKPSTMTORBPER, COSIPSTMT,
    #                 MASKPREMTSEARCHABILITY, MASKPSTMTSEARCHABILITY, CEAFTERMT]

    # filenames = [   "MASKPREMTBH1", "MASKPREMTBH2", "MASKPREMTBHNS1", "MASKPREMTBHNS2",
    #                 "MASKPREMTnonBH", "MASKPREMTSEMAJ", "MASKPREMTnegCE", "MASKPREMTposCE", "MASKFIRSTMT",
    #                 "MASKPSTMTBH1", "MASKPSTMTBH2", "MASKPSTMTBHNS1", "MASKPSTMTBHNS2", "MASKPSTMTnonBH", "MASKPSTMTSEMAJ", 
    #                 "MASKPSTMTnegCE", "MASKPSTMTposCE", "MASKLASTMT", "MASKTYPECHANGE1", "MASKTYPECHANGE2",
    #                 "ORBITALPERIODPREMT", "ORBITALPERIODPSTMT","MASKPREMTORBPER", "COSIPREMT", "MASKPSTMTORBPER", "COSIPSTMT",
    #                 "MASKPREMTSEARCHABILITY", "MASKPSTMTSEARCHABILITY","CEAFTERMT"]

    # for e in arrays_to_save:
    #     print(len(e))


    calc.print_system_population_counts(
        start_time, SP, (MASKMTinSP, MASKFIRSTMT), (MASKSPBH1, MASKPREMTBH1),
        (MASKSPBH2, MASKPREMTBH2), (MASKSPunb, MASKSPdco, MASKSPmrgr), printer=print)
    calc.print_mass_transfer_phase_counts(
        'pre', MASKPREMTBHNS1, MASKPREMTBHNS2, MASKPREMTnonBH, MASKPREMTSEMAJ, MASKPREMTORBPER,
        MASKPREMTSEARCHABILITY, MASKPREMTposCE, MASKPREMTnegCE, printer=print)
    calc.print_mass_transfer_phase_counts(
        'pst', MASKPSTMTBHNS1, MASKPSTMTBHNS2, MASKPSTMTnonBH, MASKPSTMTSEMAJ, MASKPSTMTORBPER,
        MASKPSTMTSEARCHABILITY, MASKPSTMTposCE, MASKPSTMTnegCE, printer=print)
    print(f"Total MT events:  {np.sum(MT['EVENTSMT'])}") 
    calc.print_white_dwarf_counts(MT, printer=print)

    calc.print_black_hole_main_sequence_counts(
        MASKPREMTBHMS1, MASKPREMTBHMS2, MASKPSTMTBHMS1, MASKPSTMTBHMS2, MASKLASTMT, printer=print)
    calc.print_black_hole_main_sequence_cut_counts(
        'semimajor axis < 3.0 AU', MASKPREMTSEMAJ, MASKPSTMTSEMAJ,
        (MASKPREMTBHMS1, MASKPREMTBHMS2), (MASKPSTMTBHMS1, MASKPSTMTBHMS2), MASKLASTMT, printer=print)
    calc.print_black_hole_main_sequence_cut_counts(
        'orbital period < 70 days', MASKPREMTORBPER, MASKPSTMTORBPER,
        (MASKPREMTBHMS1, MASKPREMTBHMS2), (MASKPSTMTBHMS1, MASKPSTMTBHMS2), MASKLASTMT, printer=print)
    calc.print_black_hole_main_sequence_cut_counts(
        'orbital period < 30 days', None, MASKPSTMTORBPER_masuda,
        None, (MASKPSTMTBHMS1, MASKPSTMTBHMS2), MASKLASTMT, printer=print)
    calc.print_black_hole_main_sequence_cut_counts(
        'semimajor axis < 0.4 AU', None, MASKPSTMTSEMAJ_masuda,
        None, (MASKPSTMTBHMS1, MASKPSTMTBHMS2), MASKLASTMT, printer=print)

    calc.print_black_hole_main_sequence_cut_counts(
        'orbital inclination (COSI) <  np.cos(np.deg2rad(89.99))', MASKPREMTSEARCHABILITY,
        MASKPSTMTSEARCHABILITY, (MASKPREMTBHMS1, MASKPREMTBHMS2),
        (MASKPSTMTBHMS1, MASKPSTMTBHMS2), MASKLASTMT, printer=print)

    SP_mask_hdu, MT_mask_hdu = build_mask_hdus(
        [MASKSPBH1, MASKSPBH2, MASKSPunb, MASKSPdco, MASKSPmrgr, MASKMTinSP, ORBITALPERIODSP],
        [MASKPREMTBH1, MASKPREMTBH2, MASKPREMTBHNS1, MASKPREMTBHNS2, MASKPREMTBHMS1, MASKPREMTBHMS2,
         MASKPREMTnonBH, MASKPREMTSEMAJ, MASKPREMTnegCE, MASKPREMTposCE, MASKFIRSTMT,
         MASKPSTMTBH1, MASKPSTMTBH2, MASKPSTMTBHNS1, MASKPSTMTBHNS2, MASKPSTMTBHMS1, MASKPSTMTBHMS2,
         MASKPSTMTnonBH, MASKPSTMTSEMAJ, MASKPSTMTnegCE, MASKPSTMTposCE, MASKLASTMT, MASKTYPECHANGE1, MASKTYPECHANGE2,
         ORBITALPERIODPREMT, ORBITALPERIODPSTMT, MASKPREMTORBPER, COSIPREMT, MASKPSTMTORBPER, COSIPSTMT,
         MASKPREMTSEARCHABILITY, MASKPSTMTSEARCHABILITY, CEAFTERMT, MASKPREMTSEMAJ_masuda, MASKPSTMTSEMAJ_masuda,
         MASKPREMTORBPER_masuda, MASKPSTMTORBPER_masuda])
    hdu.append(SP_mask_hdu)
    hdu.append(MT_mask_hdu)
    hdu.close()


    e = datetime.now()
    # Displays Time
    current_time = utils.processing_time_label(e)
    duration = e - s
    print(" \n Finish time :", current_time)