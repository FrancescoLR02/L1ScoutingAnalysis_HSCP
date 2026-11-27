import numpy as np
import uproot
import awkward as ak
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from tqdm import tqdm
import pandas as pd
import sys
import os

import mplhep as hep
import hist
from tqdm import tqdm


def get_matched_gen_indices(kf_eta, kf_phi, gen_eta, gen_phi, dr_threshold=0.3):

    reco_eta, gen_eta_cross = ak.unzip(ak.cartesian((kf_eta, gen_eta), nested=True))
    reco_phi, gen_phi_cross = ak.unzip(ak.cartesian((kf_phi, gen_phi), nested=True))

    deta = reco_eta - gen_eta_cross
    dphi = reco_phi - gen_phi_cross
    dphi = (dphi + np.pi) % (2 * np.pi) - np.pi
    dr = np.sqrt(deta**2 + dphi**2)

    best_gen_idx = ak.argmin(dr, axis=2)
    best_dr = ak.min(dr, axis=2)

    valid_mask = ak.fill_none(best_dr < dr_threshold, False)
    
    # Replace the Gen index with None if it failed the threshold
    matched_gen_idx = ak.mask(best_gen_idx, valid_mask)
    
    return matched_gen_idx

def build_matched_dataframe(Events, dr_threshold=0.3):

    genBeta = Events['Gen_beta'].array()
    kfEta = Events['L1KBMTFSkimmed_eta'].array()
    kfPhi = Events['L1KBMTFSkimmed_phi'].array()
    genEta = Events['Gen_eta'].array()
    genPhi = Events['Gen_phi'].array()
    
    nStubs = Events['L1KBMTFSkimmed_nStub'].array()
    quality = Events['L1KBMTFSkimmed_hwQual'].array()
    
    kfS1BX = Events['L1KBMTFSkimmed_s1Bx'].array()
    kfS2BX = Events['L1KBMTFSkimmed_s2Bx'].array()
    kfS3BX = Events['L1KBMTFSkimmed_s3Bx'].array()
    kfS4BX = Events['L1KBMTFSkimmed_s4Bx'].array()
    
    ResS1 = Events['L1KBMTFSkimmed_s1TrackResidual'].array()
    ResS2 = Events['L1KBMTFSkimmed_s2TrackResidual'].array()
    ResS3 = Events['L1KBMTFSkimmed_s3TrackResidual'].array()
    ResS4 = Events['L1KBMTFSkimmed_s4TrackResidual'].array()

    ResPhiS1 = Events['L1KBMTFSkimmed_s1TrackPhiResidual'].array()
    ResPhiS2 = Events['L1KBMTFSkimmed_s2TrackPhiResidual'].array()
    ResPhiS3 = Events['L1KBMTFSkimmed_s3TrackPhiResidual'].array()
    ResPhiS4 = Events['L1KBMTFSkimmed_s4TrackPhiResidual'].array()
    

    matched_gen_idx = get_matched_gen_indices(kfEta, kfPhi, genEta, genPhi, dr_threshold)
    

    matched_gen_beta = genBeta[matched_gen_idx]
    
    
    # Stack the 4 BX arrays along a new innermost axis to group them per track
    bxs = ak.concatenate([
        kfS1BX[:, :, np.newaxis],
        kfS2BX[:, :, np.newaxis],
        kfS3BX[:, :, np.newaxis],
        kfS4BX[:, :, np.newaxis]
    ], axis=2)
    
    # Vectorized filtering out of -99
    valid_bxs = bxs[bxs != -99]

    event_indices = ak.broadcast_arrays(ak.local_index(kfEta, axis=0), kfEta)[0]

    df_dict = {
        "event_number": ak.flatten(event_indices, axis=1),
        
        # Convert the filtered BX arrays into standard Python lists inside the column
        "kf_Bx": ak.flatten(valid_bxs, axis=1).to_list(),
        
        "gen_beta": ak.fill_none(ak.flatten(matched_gen_beta, axis=1), np.nan),
        "nStubs": ak.flatten(nStubs, axis = 1),
        "quality": ak.flatten(quality, axis = 1),
#        "chi2": ak.flatten(),
        
        "ResS1": ak.flatten(ResS1, axis=1),
        "ResS2": ak.flatten(ResS2, axis=1),
        "ResS3": ak.flatten(ResS3, axis=1),
        "ResS4": ak.flatten(ResS4, axis=1),

        # Corrected the copy-paste typo here as well:
        "ResPhiS1": ak.flatten(ResPhiS1, axis=1),
        "ResPhiS2": ak.flatten(ResPhiS2, axis=1),
        "ResPhiS3": ak.flatten(ResPhiS3, axis=1),
        "ResPhiS4": ak.flatten(ResPhiS4, axis=1),
    }

    return pd.DataFrame(df_dict)