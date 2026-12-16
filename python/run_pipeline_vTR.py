#!/usr/bin/env python3
"""
ClinicalASL - variable-TR (vTR) multi-delay pCASL pipeline. RESEARCH ONLY: not part of the clinical (QMS) release
and not in the Docker image. Same interface as run_pipeline.py; default config config_vTR.json.

Usage: python run_pipeline_vTR.py inputdir outputdir workingdir [--mode cvr|single] [--inference-method ssvb|vaby]
       [--config cfg.json]

Repository: https://github.com/JSIERO/ClinicalASL
Author: Jeroen Siero, UMC Utrecht
License: BSD 3-Clause License
"""

import argparse
import json
import logging
import os
import sys
from clinical_asl_pipeline import main_pipeline_vTR as main_pipeline
from clinical_asl_pipeline.utils.load_parameters import load_parameters
from clinical_asl_pipeline.utils.setup_logging import setup_logging
from clinical_asl_pipeline.__version__ import __version__ as TOOL_VERSION
from clinical_asl_pipeline.utils.banner import log_pipeline_banner
from run_pipeline import format_config_for_display


def run_pipeline(inputdir, outputdir, workingdir, inference_method=None, config_path=None, mode=None):
    if config_path is None:
        config_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'clinical_asl_pipeline', 'config', 'config_vTR.json')
    params = load_parameters(config_path=config_path)
    if inference_method:
        params['inference_method'] = inference_method
    params = main_pipeline.apply_analysis_mode(params, mode)

    os.makedirs(outputdir, exist_ok=True)
    setup_logging(outputdir)
    log_pipeline_banner(TOOL_VERSION)
    logging.info("ClinicalASL vTR pipeline started - RESEARCH ONLY, not for clinical use")
    logging.info(f"Input: {inputdir}")
    logging.info(f"Output: {outputdir}")
    logging.info(f"Working Directory: {workingdir}")
    logging.info(f"Config used: {config_path}")
    logging.info(f"Inference method: {params['inference_method']}")
    logging.info(f"Mode: {params['mode']} (contexts: {params['ASL_CONTEXT']})")
    logging.info(f"Configuration parameters:\n{format_config_for_display(params)}")
    with open(os.path.join(outputdir, 'config_used.json'), 'w') as f:
        json.dump(params, f, indent=4)

    main_pipeline.mri_diamox_umcu_clinicalasl_cvr(inputdir, outputdir, workingdir, params)
    logging.info("ClinicalASL vTR pipeline finished successfully.")


def main():
    p = argparse.ArgumentParser(description="ClinicalASL variable-TR (vTR) pipeline - RESEARCH ONLY")
    p.add_argument("inputdir", help="subject directory with the DICOM data (vTR ASL + M0 series)")
    p.add_argument("outputdir", help="output directory for the result DICOMs and the log")
    p.add_argument("workingdir", help="working directory for intermediate files")
    p.add_argument("--inference-method", default=None, choices=["ssvb", "vaby"],
                   help="overrides inference_method in the config")
    p.add_argument("--mode", default=None, choices=list(main_pipeline.ANALYSIS_MODES),
                   help="'cvr': pre/post acetazolamide -> CBF/AAT (+ATA) + CVR; 'single': one vTR scan. Default: config")
    p.add_argument("--config", default=None, help="config JSON (default config_vTR.json)")
    p.add_argument("--version", action="version", version=f"ClinicalASL {TOOL_VERSION} (vTR research)")
    a = p.parse_args()
    try:
        run_pipeline(a.inputdir, a.outputdir, a.workingdir, inference_method=a.inference_method,
                     config_path=a.config, mode=a.mode)
    except Exception as e:
        logging.exception(f"ClinicalASL vTR pipeline failed: {e}")
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
