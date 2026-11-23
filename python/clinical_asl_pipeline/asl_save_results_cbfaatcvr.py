"""
ClinicalASL - Clinical Arterial Spin Labeling processing pipeline

Repository: https://github.com/JSIERO/ClinicalASL

Author: Jeroen Siero
Institution: UMCU (University Medical Center Utrecht), The Netherlands
Contact: j.c.w.siero@umcutrecht.nl

Description:
    This script saves CBF, AAT, ATA, and CVR results for a subject after ASL processing.
    It loads registered and original NIfTI images, creates combined masks, computes CVR,
    applies smoothing, and saves results as NIfTI, PNG, and DICOM files for further analysis and PACS export.

    Main steps:
    - Load CBF, AAT, ATA, and mask images for both baseline and stimulus conditions
      (single mode, --mode single: one scan, no stimulus/registration/CVR).
    - Prepare nanmasks to handle non-brain voxels and combine baseline/stimulus masks.
    - Compute CVR (Cerebrovascular Reactivity) as the difference between stimulus and baseline CBF.
    - Apply spatial smoothing to CVR and AAT maps, with method-dependent logic for AAT smoothing.
    - Define output fields for saving (CBF, AAT, ATA, CVR) and their visualization parameters.
    - Save results in three formats:
        * NIfTI: for quantitative analysis and further processing.
        * DICOM: for clinical PACS integration, using appropriate tags and templates.
        * PNG: for quick visualization and quality control.
    - Modular helper functions are used for saving in each format, with logging for traceability.

    This script is intended to be called as part of the ClinicalASL pipeline after ASL quantification
    and registration steps are complete.

License: BSD 3-Clause License
"""

import os
import logging
import numpy as np
import nibabel as nib
from pydicom.uid import generate_uid
from clinical_asl_pipeline.asl_smooth_image import asl_smooth_image
from clinical_asl_pipeline.utils.save_figure_to_png import save_figure_to_png
from clinical_asl_pipeline.utils.save_png_to_dicom import save_png_to_dicom  
from clinical_asl_pipeline.utils.save_data_nifti import save_data_nifti
from clinical_asl_pipeline.utils.dicom_common import DISCLAIMER
from clinical_asl_pipeline.utils.save_data_dicom_grayscale import save_data_dicom as save_data_dicom_grayscale
from clinical_asl_pipeline.utils.save_data_dicom_color import save_data_dicom as save_data_dicom_color

def asl_save_results_cbfaatcvr(subject):
    # CVR mode: baseline + stimulus (pre/post ACZ). Single mode (--mode single): one scan, CBF/AAT/ATA only.
    cvr = 'stimulus' in subject['ASL_CONTEXT']
    has_ata = 'ATA' in subject['dicom_typetags_by_context']['baseline']

    # === Load data ===
    subject['baseline']['CBF'] = nib.load(subject['baseline']['QASL_CBF_path']).get_fdata()
    subject['baseline']['AAT'] = nib.load(subject['baseline']['QASL_AAT_path']).get_fdata()
    if has_ata:
        subject['baseline']['ATA'] = nib.load(subject['baseline']['QASL_ATA_path']).get_fdata()
    subject['baseline']['mask'] = nib.load(subject['baseline']['mask_path']).get_fdata()
    subject['baseline']['nanmask'] = np.where(subject['baseline']['mask'], 1.0, np.nan)

    if cvr:
        subject['stimulus']['CBF'] = nib.load(subject['stimulus']['QASL_CBF_path']).get_fdata()
        subject['stimulus']['CBF_2baseline'] = nib.load(subject['stimulus']['CBF_2baseline_path']).get_fdata()
        subject['stimulus']['AAT'] = nib.load(subject['stimulus']['QASL_AAT_path']).get_fdata()
        subject['stimulus']['AAT_2baseline'] = nib.load(subject['stimulus']['AAT_2baseline_path']).get_fdata()
        if has_ata:
            subject['stimulus']['ATA'] = nib.load(subject['stimulus']['QASL_ATA_path']).get_fdata()
            subject['stimulus']['ATA_2baseline'] = nib.load(subject['stimulus']['ATA_2baseline_path']).get_fdata()
        subject['stimulus']['mask'] = nib.load(subject['stimulus']['mask_path']).get_fdata()
        subject['stimulus']['mask_2baseline'] = nib.load(subject['stimulus']['mask_2baseline_path']).get_fdata()
        subject['stimulus']['nanmask'] = np.where(subject['stimulus']['mask_2baseline'], 1.0, np.nan)

        # === Mask prep ===
        subject['stimulus']['nanmask_2baseline'] = np.where(subject['stimulus']['mask_2baseline'], 1.0, np.nan)
        subject['nanmask_combined'] = subject['baseline']['nanmask'] * subject['stimulus']['nanmask_2baseline']

        # === Compute CVR ===
        subject['CVR'] = subject['stimulus']['CBF_2baseline'] - subject['baseline']['CBF']
    else:
        subject['nanmask_combined'] = subject['baseline']['nanmask']

    # === Compute CBF wholebrain (stimulus scan in CVR mode, the single scan otherwise) ===
    cbf_ref = subject['stimulus'] if cvr else subject['baseline']
    cbf_ref['CBF_wholebrain'] = np.nanmedian(cbf_ref['CBF'] * cbf_ref['nanmask']) # median CBF in wholebrain mask

    # === Set range_cbf based on CBF wholebrain (stimulus scan in CVR mode) ===
    # Note we use a factor 1/0.8=1.25 to convert whole brain CBF to gray matter CBF  this factor is based on 100+ patients plotting WB CBF vs CBF GM
    wb_cbf = cbf_ref['CBF_wholebrain']
    gm_cbf = wb_cbf * 1.25  # WB → GM conversion factor (1/0.8)

    # Three ranges for GM CBF:
    # <60 → 0–75 ml/100g/min
    # 60–80 → 0–100 ml/100g/min
    # >80 → 0–125 ml/100g/min
    if np.isnan(gm_cbf):
        subject['range_cbf'] = (0, 100)  # sensible fallback
        logging.warning("GM CBF is NaN, defaulting CBF range to (0, 100) ml/100g/min.")
    elif gm_cbf < 60:
        subject['range_cbf'] = (0, 75)
        logging.info(f"GM CBF < 60 → setting range {subject['range_cbf']} ml/100g/min.")
    elif gm_cbf > 80:
        subject['range_cbf'] = (0, 125)
        logging.info(f"GM CBF > 80 → setting range {subject['range_cbf']} ml/100g/min.")
    else:  # 60 ≤ GM CBF ≤ 80
        subject['range_cbf'] = (0, 100)
        logging.info(f"GM CBF 60–80 → setting range {subject['range_cbf']} ml/100g/min.")
        
    # === Apply smoothing, use nanmask to preserve outside brain edges ===
    if cvr:
        subject['CVR_smth'] = asl_smooth_image(subject['CVR'] * subject['nanmask_combined'], 2, subject['FWHM'], subject['baseline']['VOXELSIZE'])

    # do not smooth AAT when using QASL SSVB (inherently does spatial smoothing)
    if subject['inference_method'] == 'ssvb':
        subject['baseline']['AAT_smth'] = subject['baseline']['AAT']
        if cvr:
            subject['stimulus']['AAT_smth'] = subject['stimulus']['AAT']
            subject['stimulus']['AAT_2baseline_smth'] = subject['stimulus']['AAT_2baseline']
    # do smooth AAT when using QASL VABY or BASIl
    else:
        subject['baseline']['AAT_smth'] = asl_smooth_image(subject['baseline']['AAT'] * subject['baseline']['nanmask'], 2, subject['FWHM'], cbf_ref['VOXELSIZE'])
        if cvr:
            subject['stimulus']['AAT_smth'] = asl_smooth_image(subject['stimulus']['AAT'] * subject['stimulus']['nanmask'], 2, subject['FWHM'], subject['stimulus']['VOXELSIZE'])
            subject['stimulus']['AAT_2baseline_smth'] = asl_smooth_image(subject['stimulus']['AAT_2baseline'] * subject['stimulus']['nanmask_2baseline'], 2, subject['FWHM'], subject['stimulus']['VOXELSIZE'])

    # === Define output lists ===
    # for all the context data, baseline, stimulus

    fields_main = [
        ('CBF', 'range_cbf', 'CBF', 'viridis', 'output_CBF_path'),
        ('AAT_smth', 'range_AAT', 'AAT', 'devon', 'output_AAT_path'),
        ('ATA', 'range_ATA', 'ATA', 'viridis', 'output_ATA_path'),
    ]
    fields_cvr = [
        ('CVR_smth', 'range_cvr', 'CVR', 'vik', 'output_CVR_path'),
    ]
    fields_2baseline = [ # for the registered stimulus output to baseline
        ('CBF_2baseline', 'range_cbf', 'CBF', 'viridis', 'CBF_2baseline_path'),
        ('AAT_2baseline_smth', 'range_AAT', 'AAT', 'devon', 'AAT_2baseline_path'),
        ('ATA_2baseline', 'range_ATA', 'ATA', 'viridis', 'ATA_2baseline_path'),
    ]

    # === Helper: Map context → context_study_tag ===
    def get_context_study_tag(context):
        idx = subject['ASL_CONTEXT'].index(context)
        return subject['context_study_tags'][idx]

    # === Helper: map name, e.g. 'ASL CBF preACZ' / 'ASL_CBF_preACZ'; single mode has no study tag: 'ASL CBF' ===
    def map_name(type_tag, context_study_tag, sep=' '):
        return sep.join(x for x in ('ASL', type_tag, context_study_tag) if x)

    # === Helper: Save NIfTI + DICOM ===
    def save_nifti_and_dicom(context, fields, allow_dicom=True):
        context_study_tag = get_context_study_tag(context)
        series_number_incr = 0  # Initialize series number increment for DICOM, will increment for each DICOM typetag saved except CVR and when allow_dicom is False

        for field, range_tag, type_tag, cmap, output_path in fields:
            data = subject[context].get(field) if field != 'CVR_smth' else subject['CVR_smth']
            path = subject[context].get(output_path) if field != 'CVR_smth' else subject['output_CVR_path']
            template = subject[context]['sourceNIFTI_path'] if field != 'CVR_smth' else subject['baseline']['sourceNIFTI_path']

            if data is not None and path:
                save_data_nifti(data, path, template, 1, None, None)
                
                if allow_dicom:
                    series_number_incr += 1
                    try:
                        dcm_source_path = subject[context].get('sourceDCM_path', None)
                        dcm_outputdir = subject['DICOMoutputdir']

                        # Compose SeriesDescription
                        if type_tag == 'CVR':
                            name = f'ASL {type_tag}'
                        else:
                            name = map_name(type_tag, context_study_tag)

                        # Apply brain mask: non-brain voxels become 0, mapping to
                        # PALETTE COLOR LUT index 0 (black background)
                        data_masked = np.nan_to_num(data * subject['nanmask_combined'], nan=0.0)

                        # Quantitative grayscale (for ROI readout, W/L)
                        save_data_dicom_grayscale(
                            data_masked,                            
                            dcm_source_path,
                            dcm_outputdir,
                            name, 
                            subject[range_tag],
                            type_tag,
                            series_number_incr,
                        ) # e.g., "ASL_CBF_postACZ_915_1.dcm"

                        # Color visualization (PALETTE COLOR)
                        save_data_dicom_color(
                            data_masked,                            
                            dcm_source_path,
                            dcm_outputdir,
                            f"{name} COLOR", 
                            subject[range_tag],
                            type_tag,
                            series_number_incr + 100, # offset to avoid series number collision
                            colormap_name=cmap,
                            mask=subject['nanmask_combined'],
                        ) # e.g., "ASL_CBF_postACZ_1015_1.dcm"
                    except Exception as e:
                        logging.error(f"Failed to save DICOM for {type_tag} ({context_study_tag}): {e}")
                        raise  # a missing series must fail the run (non-zero exit for IMAGR)

    # === Helper: Save PNG ===
    def save_png(context, fields):
        context_study_tag = get_context_study_tag(context)
        for field, range_tag, type_tag, cmap, _ in fields:
            data = subject[context].get(field) if field != 'CVR_smth' else subject['CVR_smth']            
            if data is not None:
                if field == 'CVR_smth':
                    png_name = 'ASL_CVR'
                    title_name = f'ASL CVR [{DISCLAIMER}]'
                else:
                    png_name = map_name(type_tag, context_study_tag, '_')  # e.g., ASL_CBF_preACZ
                    title_name = f"{map_name(type_tag, context_study_tag)} [{DISCLAIMER}]"  # e.g., ASL CBF preACZ
                
                save_figure_to_png(data, subject['nanmask_combined'], subject[range_tag],
                                    subject['RESULTSdir'], png_name, title_name, type_tag, cmap)                

                logging.info(f"Saved PNG: {png_name}.png")

    # === Execute saves ===    
    #   Save NIfTI and DICOM for baseline and stimulus (single mode: baseline only, no CVR)
    save_nifti_and_dicom('baseline', fields_main)
    if cvr:
        save_nifti_and_dicom('baseline', fields_cvr)
        save_nifti_and_dicom('stimulus', fields_main)
        save_nifti_and_dicom('stimulus', fields_2baseline, allow_dicom=False)

    # Save PNGs for baseline and stimulus
    save_png('baseline', fields_main + (fields_cvr if cvr else []))
    if cvr:
        save_png('stimulus', fields_2baseline)
        
    # Save PNG as DICOMs
    # Generate a unique SeriesInstanceUID for the DICOM PNG series
    series_instance_uid = generate_uid() 

    instance_number = 0
    if cvr:
        png_name = 'ASL_CVR'
        input_png_path =  os.path.join(subject['RESULTSdir'], f"{png_name}.png")
        output_dcm_path = os.path.join(subject['DICOMoutputdir'], f"{png_name}.dcm")
        dcm_source_path = subject['baseline']['sourceDCM_path']
        series_description = f"ASL CVR" 
        instance_number = 1  # first instance number for CVR
        save_png_to_dicom(input_png_path, output_dcm_path, series_description, series_instance_uid, instance_number, dcm_source_path)

    # Save PNGs as DICOM for each context and type_tag
    for _, _, type_tag, _, _ in fields_main:
        for context in subject['ASL_CONTEXT']:
            context_study_tag = get_context_study_tag(context)
            png_name = map_name(type_tag, context_study_tag, '_') # e.g., ASL_CBF_preACZ
            input_png_path = os.path.join(subject['RESULTSdir'], f"{png_name}.png")
            output_dcm_path = os.path.join(subject['DICOMoutputdir'], f"{png_name}.dcm") # e.g., ASL_CBF_preACZ_PNG_999.dcm
            series_description = map_name(type_tag, context_study_tag)  # e.g., ASL CBF preACZ
            instance_number += 1
            if subject[context].get(type_tag) is not None:
                try:
                    dcm_source_path = subject[context].get('sourceDCM_path', None)
                    logging.info(f"Saving PNG as DICOM for {context_study_tag} {type_tag} to {output_dcm_path}")
                    save_png_to_dicom(input_png_path, output_dcm_path, series_description, series_instance_uid, instance_number, dcm_source_path )
                except Exception as e:
                    logging.error(f"Failed to save PNG as DICOM for {type_tag} {context_study_tag}: {e}")
                    raise  # a missing PNG DICOM must fail the run (non-zero exit for IMAGR)

    # === Final log ===
    logging.info(f"Results complete: PACS-ready DICOMS, NIFTI, .png's saved for subject {subject['SUBJECTdir']}")
