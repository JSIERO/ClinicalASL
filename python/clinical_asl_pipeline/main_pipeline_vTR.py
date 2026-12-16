"""
ClinicalASL - variable-TR (vTR) multi-delay pCASL pipeline. RESEARCH ONLY: not part of the clinical (QMS) release,
not in the Docker image (.dockerignore), outputs labelled RESEARCH.

Repository: https://github.com/JSIERO/ClinicalASL
Author: Jeroen Siero, UMC Utrecht

Same steps as the clinical multi-delay Look-Locker (MD-LL) pipeline (main_pipeline.py), reusing its functions where
the acquisition does not matter (DICOM conversion, DICOM selection, HD-BET, ANTs motion correction, stimulus->baseline
registration, results/DICOM export). vTR-specific here:
  - separate M0 series per context (dicomseries_description_patterns[1] + m0_study_tags), TR_M0 from the config:
    the presaturation-to-readout time (2.0 s), not the examcard TR (3.0 s); QASL --tr drives the short-TR M0
    correction, and 3.0 s overestimates CBF by ~15 % at T1t 1.3 s (collaborator report, Dec 2026)
  - PLDs and label durations (tau) per PLD from the config, no Look-Locker correction
  - volume order of the source NIfTI set in the config (vtr_volume_order 'tis' | 'rpt', vtr_label_order 'ct' | 'tc'),
    rewritten to PLD blocks of control/label pairs for QASL (--ibf=tis --iaf=ct); the number of repeats follows from
    the data size
  - ASL and M0 come from different series: both used as dcm2niix-scaled (Philips precise float) values
  - outlier repeat rejection as in MD-LL (median/MAD of mean deltaM), skipped with fewer than 3 repeats
  - QASL fits: AAT from all PLDs; CBF from cbf_pld_index (default all PLDs, same fit as AAT);
    optional ATA from ata_pld_index with the arterial component off (default off)
Data order and the M0 matching are not yet validated on vTR data: check the per-PLD deltaM sign check in the log.

License: BSD 3-Clause License
"""

import os
import fnmatch
import logging
import warnings
import numpy as np
import nibabel as nib
from clinical_asl_pipeline import main_pipeline as mdll
from clinical_asl_pipeline.asl_convert_dicom_to_nifti import asl_convert_dicom_to_nifti
from clinical_asl_pipeline.asl_extract_params_dicom import asl_extract_params_dicom
from clinical_asl_pipeline.asl_motion_correction import asl_motion_correction
from clinical_asl_pipeline.asl_registration_stimulus_to_baseline import asl_registration_stimulus_to_baseline
from clinical_asl_pipeline.utils.run_bet_mask import run_bet_mask
from clinical_asl_pipeline.utils.save_data_nifti import save_data_nifti
from clinical_asl_pipeline.utils.append_filename import append_or
from clinical_asl_pipeline.utils.run_command_with_logging import run_command_with_logging
import clinical_asl_pipeline.asl_save_results_cbfaatcvr as save_results
import clinical_asl_pipeline.utils.dicom_common as dicom_common
import clinical_asl_pipeline.utils.save_png_to_dicom as save_png_to_dicom

ANALYSIS_MODES = mdll.ANALYSIS_MODES
# Replaces the clinical label on every PNG/DICOM of a vTR run (longest SeriesDescription 63 of 64 characters)
RESEARCH_DISCLAIMER = "ClinicalASL vTR RESEARCH, NOT CE MARKED"


def apply_analysis_mode(params, mode=None):
    # 'cvr': baseline + stimulus (preACZ/postACZ), 'single': one vTR scan (newest SOURCE series, no study-tag filter)
    mode = mode or params.get('mode', 'cvr')
    if mode not in ANALYSIS_MODES:
        raise ValueError(f"Unknown mode '{mode}', choose from {ANALYSIS_MODES}")
    params['mode'] = mode
    if mode == 'single':
        params['ASL_CONTEXT'] = ['baseline']
        params['context_study_tags'] = ['']
        params['m0_study_tags'] = ['']
    return params


def prepare_input_output_paths(subject):
    has_ata = subject.get('ata_pld_index') is not None
    subject['dicom_typetags_by_context'] = {
        'baseline': ['CBF', 'AAT'] + (['ATA'] if has_ata else []) + ['CVR'],
        'stimulus': ['CBF', 'AAT'] + (['ATA'] if has_ata else []),
    }
    asl = subject['ASLdir']
    subject['output_CVR_path'] = os.path.join(asl, 'CVR.nii.gz')
    for context in subject['ASL_CONTEXT']:
        c = subject[context] = {}
        c['PLDall_controllabel_path'] = os.path.join(asl, f'{context}_allPLD_controllabel.nii.gz')
        c['mask_path'] = os.path.join(asl, f'{context}_M0_brain_mask.nii.gz')
        c['M0_path'] = os.path.join(asl, f'{context}_M0.nii.gz')
        c['QASL_AAT_dir'] = os.path.join(asl, f'{context}_QASL_allPLD_forAAT')
        c['QASL_CBF_dir'] = (c['QASL_AAT_dir'] if subject.get('cbf_pld_index') is None
                             else os.path.join(asl, f'{context}_QASL_forCBF'))
        c['QASL_ATA_dir'] = os.path.join(asl, f'{context}_QASL_forATA')
        c['QASL_CBF_path'] = os.path.join(c['QASL_CBF_dir'], 'output/native/calib_voxelwise/perfusion.nii.gz')
        c['QASL_AAT_path'] = os.path.join(c['QASL_AAT_dir'], 'output/native/arrival.nii.gz')
        c['QASL_ATA_path'] = os.path.join(c['QASL_ATA_dir'], 'output/native/calib_voxelwise/perfusion.nii.gz')
        for t in ('CBF', 'AAT', 'ATA'):
            c[f'output_{t}_path'] = os.path.join(asl, f'{context}_{t}.nii.gz')
        if context == 'stimulus':
            for t in ('CBF', 'AAT', 'ATA', 'M0'):
                c[f'{t}_2baseline_path'] = os.path.join(asl, f'{context}_{t}_2baseline.nii.gz')
            c['mask_2baseline_path'] = os.path.join(asl, f'{context}_M0_brain_mask_2baseline.nii.gz')
    logging.info("Input and derived ASL file paths prepared (vTR).")
    return subject


def get_source_data_vtr(subject, asl_tag, m0_tag, context):
    # ASL series: same selection as MD-LL (pattern 0 + study tag); M0 series: pattern 1 + M0 study tag
    subject = mdll.get_latest_source_data(subject, asl_tag, context_tag=context)
    c = subject[context]
    asl_pattern, m0_pattern = [p.upper() for p in subject['dicomseries_description_patterns'][:2]]
    if fnmatch.fnmatch(os.path.basename(c['sourceNIFTI_path']).upper(), m0_pattern):
        raise ValueError(f"Selected ASL NIfTI also matches the M0 pattern {m0_pattern}: make the patterns/tags distinct")
    m0_files = sorted(f for f in os.listdir(subject['NIFTIdir'])
                      if fnmatch.fnmatch(f.upper(), m0_pattern) and m0_tag in f and f.endswith('2.nii.gz'))
    if not m0_files:
        raise FileNotFoundError(f'No M0 NIfTI for "{m0_tag}" (pattern {m0_pattern}) in {subject["NIFTIdir"]}')
    if len(m0_files) > 1:
        warnings.warn(f'Multiple M0 NIfTIs for "{m0_tag}". Using latest.')
    c['sourceNIFTI_M0_path'] = os.path.join(subject['NIFTIdir'], m0_files[-1])
    logging.info(f"source M0 NIFTI file selected: {c['sourceNIFTI_M0_path']}")
    return subject


def extract_params_vtr(subject, context):
    # DICOM fields (TE, voxel size, slices, age, alpha) as MD-LL; timing from the config (vTR). The MD-LL function
    # adds tau to the DICOM PLDs, so give it a scalar tau and overwrite its timing fields afterwards.
    tau_cfg = subject['tau']
    subject['tau'] = float(np.atleast_1d(tau_cfg)[0])
    try:
        subject = asl_extract_params_dicom(subject, context_tag=context)
    finally:
        subject['tau'] = tau_cfg
    c = subject[context]
    plds = np.asarray(subject['PLDs'], dtype=float)
    tau = np.broadcast_to(np.asarray(subject['tau'], dtype=float), plds.shape)
    c['PLDS'], c['tau'], c['NPLDS'] = plds, tau, len(plds)
    c['TIS'] = np.around(plds + tau, 3).tolist()
    c['TR_M0'] = subject['TR_M0']
    logging.info(f"vTR timing from config: PLDs {plds.tolist()} s, tau {tau.tolist()} s, TR_M0 {c['TR_M0']} s")
    return subject


def prepare_asl_data_vtr(subject, context):
    # Rewrite the source ASL to PLD blocks of (control, label) pairs; M0 = mean over the M0 series volumes
    c = subject[context]
    data = nib.load(c['sourceNIFTI_path']).get_fdata()   # dcm2niix-scaled values (ASL and M0 are separate series)
    m0 = nib.load(c['sourceNIFTI_M0_path']).get_fdata()
    nx, ny, nz, nt = data.shape
    npld = c['NPLDS']
    if nt % (2 * npld):
        raise ValueError(f"{nt} ASL volumes is not a multiple of 2 x {npld} PLDs: check PLDs in the config")
    nrep = nt // (2 * npld)
    order = subject.get('vtr_volume_order', 'tis')
    if order == 'tis':    # source: PLD blocks, repeats, pairs
        d6 = data.reshape(nx, ny, nz, npld, nrep, 2)
    elif order == 'rpt':  # source: repeats, PLDs, pairs
        d6 = data.reshape(nx, ny, nz, nrep, npld, 2).transpose(0, 1, 2, 4, 3, 5)
    else:
        raise ValueError(f"vtr_volume_order must be 'tis' or 'rpt', not '{order}'")
    if subject.get('vtr_label_order', 'ct') == 'tc':
        d6 = d6[..., ::-1]
    c['ASL6D'] = d6    # (x, y, z, PLD, repeat, control/label)
    c['NREPEATS'] = c['NDYNS'] = nrep
    c['M0'] = m0.mean(axis=3) if m0.ndim == 4 else m0
    logging.info(f"vTR ASL: {nt} volumes = {npld} PLDs x {nrep} repeats x control/label (order '{order}')")
    save_data_nifti(d6.reshape(nx, ny, nz, nt), c['PLDall_controllabel_path'], c['sourceNIFTI_path'], 1, None, None)
    save_data_nifti(c['M0'], c['M0_path'], c['sourceNIFTI_M0_path'], 1, None, None)
    return subject


def _load6d(c):
    d = nib.load(c['PLDall_controllabel_path']).get_fdata()
    return d.reshape(*d.shape[:3], c['NPLDS'], -1, 2)


def check_and_reject_outliers_vtr(subject, context):
    # Per-PLD deltaM sign check (control - label > 0 in brain), then outlier repeats as in MD-LL step 9
    c = subject[context]
    mask = nib.load(c['mask_path']).get_fdata() > 0
    d6 = _load6d(c)
    dm = d6[..., 0] - d6[..., 1]                      # (x, y, z, PLD, repeat)
    per_pld = dm[mask].mean(axis=(0, 2))
    logging.info(f"Mean deltaM (control - label) in brain per PLD: {np.round(per_pld, 2).tolist()}")
    if np.median(per_pld) <= 0:
        logging.warning("Mean deltaM is not positive: control/label order (vtr_label_order) is probably wrong")
    nrep = d6.shape[4]
    if nrep < 3:
        logging.info(f"Outlier removal skipped: {nrep} repeat(s)")
        return subject
    per_rep = np.nan_to_num(dm.sum(axis=3)[mask], posinf=0, neginf=0).mean(axis=0)
    mu = np.median(per_rep)
    sd = 1.4826 * np.median(np.abs(per_rep - mu))
    keep = np.abs(per_rep - mu) < subject['outlier_factor'] * sd if sd > 0 else np.ones(nrep, bool)
    if keep.all():
        logging.info("Outlier removal: No outliers detected")
        return subject
    logging.info(f"Outlier removal: repeats removed (1-based): {(np.where(~keep)[0] + 1).tolist()}")
    kept = d6[:, :, :, :, keep, :]
    c['NREPEATS'] = int(keep.sum())
    c['PLDall_controllabel_path'] = append_or(c['PLDall_controllabel_path'])
    save_data_nifti(kept.reshape(*kept.shape[:3], -1), c['PLDall_controllabel_path'], c['sourceNIFTI_path'], 1, None, None)
    return subject


def qasl_fit_vtr(subject, context, outdir, pld_index=None, artoff=False):
    # One QASL fit on a subset of PLD blocks (None = all), same options as MD-LL except timing, iaf, M0 TR
    c = subject[context]
    idx = list(range(c['NPLDS'])) if pld_index is None else list(pld_index)
    infile = c['PLDall_controllabel_path']
    if len(idx) < c['NPLDS']:
        d6 = _load6d(c)[:, :, :, idx]
        infile = infile.replace('.nii.gz', f"_PLD{'-'.join(str(i + 1) for i in idx)}.nii.gz")
        save_data_nifti(d6.reshape(*d6.shape[:3], -1), infile, c['sourceNIFTI_path'], 1, None, None)
    fmt = lambda v: ",".join(f"{x:.5g}" for x in v)
    cmd = (f"qasl -i {infile} -c {c['M0_path']} -m {c['mask_path']} -o {outdir} "
           f"--inference-method={subject['inference_method']} {'--artoff ' if artoff else ''}"
           f"--plds={fmt(c['PLDS'][idx])} --bolus={fmt(c['tau'][idx])} "
           + (f"--slicedt={c['slicetime'] / 1000:.4f} " if subject['readout'] == '2D' and c['slicetime'] else "")
           + f"--t1={subject['T1t']} --t1b={subject['T1b']} --t1t={subject['T1t']} --pct={subject.get('lambda', 0.9)} "
           f"--tr={c['TR_M0']} --alpha={c['alpha']} --iaf=ct --ibf=tis --casl --cgain 1.00 --calib-aslreg "
           f"--biascorr-method=none --readout={subject['readout']} --save-calib --overwrite --threads=4")
    logging.info(f"QASL fit {os.path.basename(outdir)}: PLDs {[i + 1 for i in idx]}{' (arterial component off)' if artoff else ''}")
    run_command_with_logging(cmd)


def save_results_research(subject):
    # Clinical step 12 with the research label instead of the clinical one
    for mod in (dicom_common, save_results, save_png_to_dicom):
        mod.DISCLAIMER = RESEARCH_DISCLAIMER
    save_results.asl_save_results_cbfaatcvr(subject)


def mri_diamox_umcu_clinicalasl_cvr(inputdir, outputdir, workingdir, ANALYSIS_PARAMETERS):
    subject = dict(ANALYSIS_PARAMETERS)
    if subject.get('ASL scan') != 'multi-delay variable-TR':
        raise ValueError("main_pipeline_vTR needs 'ASL scan': 'multi-delay variable-TR' (use config_vTR.json)")
    # Step 1-2: folders, paths, DICOM -> NIfTI (all series matching the ASL and M0 patterns)
    subject = mdll.prepare_subject_paths(subject, inputdir, outputdir, workingdir)
    subject = prepare_input_output_paths(subject)
    subject = asl_convert_dicom_to_nifti(subject)

    for context, asl_tag, m0_tag in zip(subject['ASL_CONTEXT'], subject['context_study_tags'], subject['m0_study_tags']):
        logging.info(f"=== Processing context '{context}' (tags: '{asl_tag}', '{m0_tag}') - vTR RESEARCH ===")
        subject = get_source_data_vtr(subject, asl_tag, m0_tag, context)      # step 3
        subject = extract_params_vtr(subject, context)                         # step 4 (no step 5: Look-Locker)
        subject = prepare_asl_data_vtr(subject, context)                       # step 6
        subject = run_bet_mask(subject, context_tag=context)                   # step 7
        subject = asl_motion_correction(subject, context_tag=context)          # step 8
        subject = check_and_reject_outliers_vtr(subject, context)              # step 9
        c = subject[context]                                                   # step 10
        qasl_fit_vtr(subject, context, c['QASL_AAT_dir'])
        if subject.get('cbf_pld_index') is not None:
            qasl_fit_vtr(subject, context, c['QASL_CBF_dir'], subject['cbf_pld_index'])
        if subject.get('ata_pld_index') is not None:
            qasl_fit_vtr(subject, context, c['QASL_ATA_dir'], subject['ata_pld_index'], artoff=True)

    if 'stimulus' in subject['ASL_CONTEXT']:                                   # step 11
        asl_registration_stimulus_to_baseline(subject)
    save_results_research(subject)                                             # step 12
    logging.info("vTR (research) pipeline completed successfully.")
