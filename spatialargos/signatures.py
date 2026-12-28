# SpatialARGOS v1.1. Copyright 2026 Guangxu Jin. Licensed under the Apache License 2.0.
from __future__ import annotations
from typing import Dict, List
"""Colorectal lineage signatures (marker lists) and their focal or compartmental class."""


LINEAGE_SIGNATURES: Dict[str, List[str]] = {
    "B_signature":          ["MS4A1", "CD19", "CD79A", "CD79B", "CD20", "BANK1"],
    "T_signature":          ["CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "TRBC2"],
    "CD4_signature":        ["CD4", "CD40LG", "ICOS"],
    "CD8_signature":        ["CD8A", "CD8B", "GZMA", "GZMB", "GZMK", "PRF1"],
    "Treg_signature":       ["FOXP3", "IL2RA", "CTLA4", "TIGIT"],
    "Plasma_signature":     ["MZB1", "JCHAIN", "XBP1", "IGHA1", "IGHG1", "IGHG2", "IGKC"],
    "NK_signature":         ["NKG7", "GNLY", "KLRD1", "FCGR3A", "NCR1"],
    "GC_signature":         ["BCL6", "AICDA", "POU2AF1", "MEF2B", "RGS13", "LMO2"],
    "Macrophage_signature": ["CD68", "CD163", "C1QA", "C1QB", "C1QC", "LYZ"],
    "Mac_LA_signature":     ["SPP1", "TREM2", "APOE", "FABP4", "GPNMB"],
    "DC_signature":         ["CD1C", "CLEC10A", "FCER1A", "ITGAX", "LAMP3"],
    "Mast_signature":       ["TPSAB1", "TPSB2", "KIT", "CPA3", "MS4A2"],
    "Neutrophil_signature": ["S100A8", "S100A9", "FCGR3B", "CSF3R", "FPR1"],
    "Fibroblast_signature": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA"],
    "CAF_signature":        ["FAP", "ACTA2", "POSTN", "INHBA", "MMP11", "COL10A1"],
    "Smooth_muscle_signature":["MYH11", "TAGLN", "DES", "ACTG2"],
    "Endothelial_signature":["PECAM1", "VWF", "CDH5", "CLDN5", "ENG"],
    "HEV_signature":        ["MADCAM1", "GLYCAM1", "CCL19", "CCL21"],
    "Epithelial_signature": ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1"],
    "Tumor_signature":      ["EPCAM", "CEACAM5", "KRT20", "MUC13", "VIL1", "MYC"],
    "Goblet_signature":     ["MUC2", "TFF3", "CLCA1", "FCGBP", "ZG16"],
    "Enteroendocrine_signature":["CHGA", "CHGB", "PYY", "INSL5", "GCG"],
    "TLS_chemokine":        ["CXCL13", "CCL19", "CCL21"],
    "Follicular_helper":    ["CXCR5", "PDCD1", "BCL6", "ICOS"],
}


FOCAL_SIGNATURES = {
    "B_signature", "T_signature", "CD4_signature", "CD8_signature",
    "Treg_signature", "Plasma_signature", "NK_signature", "GC_signature",
    "DC_signature", "Mast_signature", "Mac_LA_signature", "TLS_chemokine",
    "Follicular_helper", "HEV_signature",
}


COMPARTMENTAL_SIGNATURES = {
    "Tumor_signature", "Epithelial_signature", "Goblet_signature",
    "Fibroblast_signature", "CAF_signature", "Smooth_muscle_signature",
    "Endothelial_signature", "Macrophage_signature", "Neutrophil_signature",
    "Enteroendocrine_signature",
}


# Structures that colorectal focal niche types form (tissue architecture recovery).
TISSUE_STRUCTURES = {'B_signature': 'follicle', 'GC_signature': 'follicle', 'Follicular_helper': 'follicle',
                     'TLS_chemokine': 'follicle', 'HEV_signature': 'follicle',
                     'T_signature': 'tzone', 'CD4_signature': 'tzone', 'CD8_signature': 'tzone',
                     'Treg_signature': 'tzone', 'NK_signature': 'tzone',
                     'Plasma_signature': 'plasma',
                     'Mac_LA_signature': 'myeloid', 'DC_signature': 'myeloid', 'Mast_signature': 'myeloid'}

# Brain signatures: six compartments and 10 focal niche types.
BRAIN_SIGNATURES = {
    'Upper_layer_neuron': ['CUX2', 'LAMP5', 'RASGRF2', 'CUX1'],
    'Deep_layer_neuron': ['BCL11B', 'FEZF2', 'TLE4', 'FOXP2', 'SEMA3E'],
    'Excitatory_neuron': ['SLC17A7', 'SATB2', 'NRGN', 'CAMK2A'],
    'Inhibitory_neuron': ['GAD1', 'GAD2', 'SST', 'PVALB', 'VIP'],
    'Oligodendrocyte_tract': ['MOBP', 'MOG', 'PLP1', 'MBP', 'CLDN11'],
    'OPC': ['PDGFRA', 'OLIG2', 'CSPG4'],
    'Astrocyte': ['GFAP', 'AQP4', 'ALDH1L1', 'SLC1A3'],
    'Reactive_astrocyte': ['CHI3L1', 'SERPINA3', 'CD44', 'C3'],
    'Microglia': ['P2RY12', 'CX3CR1', 'TMEM119', 'CSF1R'],
    'Plaque_microglia': ['TREM2', 'APOE', 'SPP1', 'CD9', 'TYROBP', 'CST7'],
    'Progenitor_zone': ['SOX2', 'PAX6', 'NES', 'HES5', 'VIM'],
    'Intermediate_progenitor': ['EOMES', 'NEUROG2', 'NEUROD1'],
    'Cycling': ['MKI67', 'TOP2A'],
    'Vascular': ['CLDN5', 'PECAM1', 'VWF', 'FLT1'],
    'Mural': ['PDGFRB', 'ACTA2', 'RGS5'],
    'Hypoxic': ['VEGFA', 'CA9', 'NDRG1'],
}
BRAIN_COMPARTMENTS = {'Upper_layer_neuron', 'Deep_layer_neuron', 'Excitatory_neuron', 'Inhibitory_neuron',
               'Oligodendrocyte_tract', 'Astrocyte'}
BRAIN_STRUCTURES = {'Upper_layer_neuron': 'neuronal', 'Deep_layer_neuron': 'neuronal', 'Excitatory_neuron': 'neuronal',
          'Inhibitory_neuron': 'neuronal', 'Oligodendrocyte_tract': 'glial', 'OPC': 'glial', 'Astrocyte': 'glial',
          'Reactive_astrocyte': 'disease', 'Microglia': 'disease', 'Plaque_microglia': 'disease',
          'Progenitor_zone': 'progenitor', 'Intermediate_progenitor': 'progenitor', 'Cycling': 'progenitor',
          'Vascular': 'vascular', 'Mural': 'vascular', 'Hypoxic': 'hypoxic'}


# ---------------------------------------------------------------------------------------------
# Organoid fidelity (Fig. 2): lineage signatures, compartments and the structure that each niche
# type or compartment belongs to, per tissue. Brain and glioblastoma use BRAIN_SIGNATURES.
# ---------------------------------------------------------------------------------------------
_VASC_IMMUNE = {'Endothelial': ['PECAM1', 'VWF', 'CDH5', 'EMCN', 'CLDN5'], 'Mural': ['PDGFRB', 'RGS5', 'ACTA2', 'MYH11'],
                'Myeloid': ['CD68', 'CD163', 'C1QA', 'LYZ', 'MARCO'], 'T_cell': ['CD3E', 'CD3D', 'CD2', 'TRAC'],
                'Cycling': ['MKI67', 'TOP2A', 'CENPF']}
KIDNEY_SIGNATURES = {
    'Proximal_tubule': ['LRP2', 'CUBN', 'SLC34A1', 'HNF4A', 'GPX3', 'MIOX'],
    'Loop_distal_tubule': ['UMOD', 'SLC12A1', 'SLC12A3', 'CALB1', 'EGF'],
    'Collecting_duct': ['AQP2', 'GATA3', 'KRT7', 'SCNN1G', 'FOXI1'],
    'Podocyte': ['NPHS1', 'NPHS2', 'PODXL', 'WT1', 'PTPRO'],
    'Endothelial': ['PECAM1', 'VWF', 'CLDN5', 'PLVAP', 'EMCN', 'FLT1'],
    'Mural': ['PDGFRB', 'ACTA2', 'RGS5', 'MYH11'],
    'Fibroblast': ['COL1A1', 'COL1A2', 'DCN', 'LUM', 'FAP', 'PDGFRA'],
    'Myeloid': ['CD68', 'CD163', 'C1QA', 'LYZ', 'CD14', 'ITGAX'],
    'T_cell': ['CD3E', 'CD3D', 'CD2', 'CD8A', 'CD4', 'TRAC'],
    'B_plasma': ['MS4A1', 'CD79A', 'JCHAIN', 'MZB1', 'IGKC'],
    'Cycling': ['MKI67', 'TOP2A', 'CENPF'],
}
HEART_SIGNATURES = dict(_VASC_IMMUNE,
    Ventricular_cardiomyocyte=['MYH7', 'MYL2', 'MYL3', 'TNNT2', 'ACTC1', 'MB'],
    Atrial_cardiomyocyte=['NPPA', 'MYL7', 'MYL4', 'MYH6'],
    Fibroblast=['DCN', 'LUM', 'COL1A1', 'COL1A2', 'PDGFRA', 'POSTN'],
    Epicardial=['WT1', 'UPK3B', 'MSLN', 'KRT19'])
LUNG_SIGNATURES = dict(_VASC_IMMUNE,
    Alveolar_type1=['AGER', 'CAV1', 'RTKN2', 'EMP2', 'CLIC5'],
    Alveolar_type2=['SFTPC', 'SFTPB', 'SFTPA1', 'SFTPA2', 'NAPSA', 'LAMP3'],
    Ciliated=['FOXJ1', 'CAPS', 'TPPP3', 'PIFO'],
    Secretory=['SCGB1A1', 'SCGB3A1', 'SCGB3A2', 'MUC5B', 'MUC5AC'],
    Basal=['KRT5', 'TP63', 'KRT17', 'KRT15'],
    Fibroblast=['DCN', 'LUM', 'COL1A1', 'COL1A2', 'PDGFRA'])

FIDELITY = {
    'gbm': dict(
        signatures=BRAIN_SIGNATURES, compartments=BRAIN_COMPARTMENTS,
        structures={'Hypoxic': 'Perinecrotic', 'Vascular': 'Microvascular', 'Mural': 'Microvascular',
                    'Progenitor_zone': 'Cellular tumor', 'Intermediate_progenitor': 'Cellular tumor',
                    'Cycling': 'Cellular tumor', 'OPC': 'Cellular tumor',
                    'Reactive_astrocyte': 'Leading edge', 'Microglia': 'Leading edge',
                    'Plaque_microglia': 'Leading edge', 'Astrocyte': 'Leading edge',
                    'Upper_layer_neuron': 'Surrounding brain', 'Deep_layer_neuron': 'Surrounding brain',
                    'Excitatory_neuron': 'Surrounding brain', 'Inhibitory_neuron': 'Surrounding brain',
                    'Oligodendrocyte_tract': 'Surrounding brain'}),
    'brain': dict(
        signatures=BRAIN_SIGNATURES, compartments=BRAIN_COMPARTMENTS,
        structures={'Upper_layer_neuron': 'Neuronal', 'Deep_layer_neuron': 'Neuronal', 'Excitatory_neuron': 'Neuronal',
                    'Inhibitory_neuron': 'Neuronal', 'Oligodendrocyte_tract': 'Glial', 'OPC': 'Glial',
                    'Astrocyte': 'Glial', 'Reactive_astrocyte': 'Glial', 'Microglia': 'Glial',
                    'Plaque_microglia': 'Glial', 'Progenitor_zone': 'Progenitor',
                    'Intermediate_progenitor': 'Progenitor', 'Cycling': 'Progenitor',
                    'Vascular': 'Vascular', 'Mural': 'Vascular'}),
    'kidney': dict(
        signatures=KIDNEY_SIGNATURES,
        compartments={'Proximal_tubule', 'Collecting_duct', 'Fibroblast', 'Loop_distal_tubule'},
        structures={'Podocyte': 'Glomerulus', 'Proximal_tubule': 'Tubule', 'Loop_distal_tubule': 'Tubule',
                    'Collecting_duct': 'Collecting duct', 'Endothelial': 'Vascular', 'Mural': 'Vascular',
                    'Fibroblast': 'Interstitium', 'Myeloid': 'Immune', 'T_cell': 'Immune', 'B_plasma': 'Immune',
                    'Cycling': 'Proliferating'}),
    'heart': dict(
        signatures=HEART_SIGNATURES, compartments={'Ventricular_cardiomyocyte', 'Fibroblast'},
        structures={'Ventricular_cardiomyocyte': 'Ventricular myocardium', 'Atrial_cardiomyocyte': 'Atrial myocardium',
                    'Fibroblast': 'Interstitium', 'Endothelial': 'Vascular', 'Mural': 'Vascular',
                    'Epicardial': 'Epicardium', 'Myeloid': 'Immune', 'T_cell': 'Immune', 'Cycling': 'Proliferating'}),
    'lung': dict(
        signatures=LUNG_SIGNATURES, compartments={'Alveolar_type1', 'Alveolar_type2', 'Fibroblast'},
        structures={'Alveolar_type1': 'Alveolus', 'Alveolar_type2': 'Alveolus', 'Ciliated': 'Ciliated epithelium',
                    'Secretory': 'Secretory epithelium', 'Basal': 'Basal layer', 'Fibroblast': 'Interstitium',
                    'Endothelial': 'Vascular', 'Mural': 'Vascular', 'Myeloid': 'Immune', 'T_cell': 'Immune',
                    'Cycling': 'Proliferating'}),
}
