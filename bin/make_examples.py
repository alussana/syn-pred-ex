#!/usr/bin/env python3

import pandas as pd
import sys

from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
from rdkit.Chem import rdFingerprintGenerator
from rdkit import DataStructs
import numpy as np
import numpy as np
import networkx as nx

############################################################################################
### Single compound feature extraction functions with error handling for invalid SMILES ####


def _smiles_to_mol(smiles: str):
    """Convert SMILES to RDKit Mol with error handling."""
    if smiles is np.nan:
        mol = np.nan
    else:
        mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    return mol


def molecular_weight(smiles: str) -> float:
    """Compute molecular weight (MW)."""
    mol = _smiles_to_mol(smiles)
    if mol is np.nan:
        return np.nan
    else:
        return Descriptors.MolWt(mol)


def logp(smiles: str) -> float:
    """Compute octanol-water partition coefficient (logP)."""
    mol = _smiles_to_mol(smiles)
    if mol is np.nan:
        return np.nan
    else:
        return Crippen.MolLogP(mol)


def tpsa(smiles: str) -> float:
    """Compute topological polar surface area (TPSA)."""
    mol = _smiles_to_mol(smiles)
    if mol is np.nan:
        return np.nan
    else:
        return rdMolDescriptors.CalcTPSA(mol)


def hbond_donors(smiles: str) -> int:
    """Count H-bond donors."""
    mol = _smiles_to_mol(smiles)
    if mol is np.nan:
        return np.nan
    else:
        return rdMolDescriptors.CalcNumHBD(mol)


def hbond_acceptors(smiles: str) -> int:
    """Count H-bond acceptors."""
    mol = _smiles_to_mol(smiles)
    if mol is np.nan:
        return np.nan
    else:
        return rdMolDescriptors.CalcNumHBA(mol)


def ring_count(smiles: str) -> int:
    """Count number of rings."""
    mol = _smiles_to_mol(smiles)
    if mol is np.nan:
        return np.nan
    else:
        return rdMolDescriptors.CalcNumRings(mol)


morgan_gen = rdFingerprintGenerator.GetMorganGenerator(
    radius=2, fpSize=2048, includeChirality=True
)


def morgan_fingerprint(smiles: str, as_numpy: bool = False):
    if smiles is np.nan:
        return np.nan
    else:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"Invalid SMILES: {smiles}")
        fp = morgan_gen.GetFingerprint(mol)
        if as_numpy:
            arr = np.zeros((2048,), dtype=np.int8)
            DataStructs.ConvertToNumpyArray(fp, arr)
            return arr
        return fp


def get_reactome(chembl_ids: str, reactome_df):
    if chembl_ids is np.nan:
        return np.nan
    chembl_list = chembl_ids.split("|")
    reactome_set = []
    for chembl in chembl_list:
        reactome_set.extend(
            reactome_df.loc[reactome_df["ChEMBL"] == chembl, "Reactome"].values
        )
    if not reactome_set:
        return np.nan
    return "|".join(reactome_set)


################################################
### Combination feature extraction functions ###


def reactome_jaccard(drug_a: str, drug_b: str, meta_df):
    """Compute Jaccard similarity between two sets of reactome pathways."""
    reactome_a = meta_df.loc[meta_df["drug_name"] == drug_a, "reactome"]
    if reactome_a.isna().values[0]:
        return np.nan
    reactome_a = set(reactome_a.values[0].split("|"))
    reactome_b = meta_df.loc[meta_df["drug_name"] == drug_b, "reactome"]
    if reactome_b.isna().values[0]:
        return np.nan
    reactome_b = set(reactome_b.values[0].split("|"))
    return len(reactome_a.intersection(reactome_b)) / len(reactome_a.union(reactome_b))


def target_jaccard(drug_a: str, drug_b: str, meta_df):
    """Compute Jaccard similarity between two sets of targets."""
    targets_a = meta_df.loc[meta_df["drug_name"] == drug_a, "target_chembl"]
    if targets_a.isna().values[0]:
        return np.nan
    targets_a = set(targets_a.values[0].split("|"))
    targets_b = meta_df.loc[meta_df["drug_name"] == drug_b, "target_chembl"]
    if targets_b.isna().values[0]:
        return np.nan
    targets_b = set(targets_b.values[0].split("|"))
    return len(targets_a.intersection(targets_b)) / len(targets_a.union(targets_b))


def tanimoto_similarity(drug_a: str, drug_b: str, meta_df):
    """Compute Tanimoto similarity between two fingerprints."""
    fp1 = meta_df.loc[meta_df["drug_name"] == drug_a, "morgan_fp"].values[0]
    fp2 = meta_df.loc[meta_df["drug_name"] == drug_b, "morgan_fp"].values[0]
    if fp1 is np.nan or fp2 is np.nan:
        return np.nan
    else:
        return DataStructs.TanimotoSimilarity(fp1, fp2)


def main():

    #######################
    ### Load input data ###

    combination_label_csv = sys.argv[1]
    compound_info_csv = sys.argv[2]
    reactome_associations_tsv = sys.argv[3]
    unseen_combinations_tsv = sys.argv[4]
    train_df_path = sys.argv[5]
    test_df_path = sys.argv[6]

    combination_df = pd.read_csv(combination_label_csv, sep=",")
    unseen_combination_df = pd.read_csv(
        unseen_combinations_tsv, sep="\t", header=None, names=["drug_a", "drug_b"]
    )
    compounds_info_df = pd.read_csv(compound_info_csv, sep=",")
    reactome_associations_df = pd.read_csv(
        reactome_associations_tsv,
        sep="\t",
        header=None,
        names=["ChEMBL", "Reactome", "Notes"],
    ).dropna()

    ######################################
    ### Build single compound metadata ###

    meta_df = compounds_info_df.drop(columns=["pubchem_cid", "target_name"])
    meta_df["molecular_weight"] = meta_df["smiles"].apply(molecular_weight)
    meta_df["logp"] = meta_df["smiles"].apply(logp)
    meta_df["tpsa"] = meta_df["smiles"].apply(tpsa)
    meta_df["hbond_donors"] = meta_df["smiles"].apply(hbond_donors)
    meta_df["hbond_acceptors"] = meta_df["smiles"].apply(hbond_acceptors)
    meta_df["ring_count"] = meta_df["smiles"].apply(ring_count)
    meta_df["morgan_fp"] = meta_df["smiles"].apply(morgan_fingerprint)
    meta_df["reactome"] = meta_df["target_chembl"].apply(
        lambda x: get_reactome(x, reactome_associations_df)
    )

    reactome_ids = set(
        "|".join(list(meta_df["reactome"].dropna().values)).split("|")
    )  # unique reactome ids present in the dataset
    target_ids = set(
        "|".join(list(meta_df["target_chembl"].dropna().values)).split("|")
    )  # unique target chembl ids present in the dataset

    ###################################################
    ### Build compound combination features (train) ###

    combination_df["reactome_jaccard"] = combination_df.apply(
        lambda row: reactome_jaccard(row["drug_a"], row["drug_b"], meta_df), axis=1
    )
    combination_df["target_jaccard"] = combination_df.apply(
        lambda row: target_jaccard(row["drug_a"], row["drug_b"], meta_df), axis=1
    )
    combination_df["tanimoto_similarity"] = combination_df.apply(
        lambda row: tanimoto_similarity(row["drug_a"], row["drug_b"], meta_df), axis=1
    )

    G_s = nx.Graph()
    G_s.add_edges_from(
        combination_df[combination_df["synergy_label"] == "synergistic"][
            ["drug_a", "drug_b"]
        ].values
    )
    combination_df["syn_preferential_attachment"] = combination_df.apply(
        lambda row: list(
            nx.preferential_attachment(G_s, [(row["drug_a"], row["drug_b"])])
        )[0][2],
        axis=1,
    )
    combination_df["syn_adamic_adar_index"] = combination_df.apply(
        lambda row: list(nx.adamic_adar_index(G_s, [(row["drug_a"], row["drug_b"])]))[
            0
        ][2],
        axis=1,
    )
    combination_df["syn_resource_allocation_index"] = combination_df.apply(
        lambda row: list(
            nx.resource_allocation_index(G_s, [(row["drug_a"], row["drug_b"])])
        )[0][2],
        axis=1,
    )

    G_a = nx.Graph()
    G_a.add_edges_from(
        combination_df[combination_df["synergy_label"] == "antagonistic"][
            ["drug_a", "drug_b"]
        ].values
    )
    combination_df["ant_syn_preferential_attachment"] = combination_df.apply(
        lambda row: list(
            nx.preferential_attachment(G_a, [(row["drug_a"], row["drug_b"])])
        )[0][2],
        axis=1,
    )
    combination_df["ant_adamic_adar_index"] = combination_df.apply(
        lambda row: list(nx.adamic_adar_index(G_a, [(row["drug_a"], row["drug_b"])]))[
            0
        ][2],
        axis=1,
    )
    combination_df["ant_resource_allocation_index"] = combination_df.apply(
        lambda row: list(
            nx.resource_allocation_index(G_a, [(row["drug_a"], row["drug_b"])])
        )[0][2],
        axis=1,
    )

    ##################################################
    ### Build compound combination features (test) ###

    unseen_combination_df["reactome_jaccard"] = unseen_combination_df.apply(
        lambda row: reactome_jaccard(row["drug_a"], row["drug_b"], meta_df), axis=1
    )
    unseen_combination_df["target_jaccard"] = unseen_combination_df.apply(
        lambda row: target_jaccard(row["drug_a"], row["drug_b"], meta_df), axis=1
    )
    unseen_combination_df["tanimoto_similarity"] = unseen_combination_df.apply(
        lambda row: tanimoto_similarity(row["drug_a"], row["drug_b"], meta_df), axis=1
    )

    unseen_combination_df["syn_preferential_attachment"] = unseen_combination_df.apply(
        lambda row: list(
            nx.preferential_attachment(G_s, [(row["drug_a"], row["drug_b"])])
        )[0][2],
        axis=1,
    )
    unseen_combination_df["syn_adamic_adar_index"] = unseen_combination_df.apply(
        lambda row: list(nx.adamic_adar_index(G_s, [(row["drug_a"], row["drug_b"])]))[
            0
        ][2],
        axis=1,
    )
    unseen_combination_df["syn_resource_allocation_index"] = (
        unseen_combination_df.apply(
            lambda row: list(
                nx.resource_allocation_index(G_s, [(row["drug_a"], row["drug_b"])])
            )[0][2],
            axis=1,
        )
    )

    unseen_combination_df["ant_syn_preferential_attachment"] = (
        unseen_combination_df.apply(
            lambda row: list(
                nx.preferential_attachment(G_a, [(row["drug_a"], row["drug_b"])])
            )[0][2],
            axis=1,
        )
    )
    unseen_combination_df["ant_adamic_adar_index"] = unseen_combination_df.apply(
        lambda row: list(nx.adamic_adar_index(G_a, [(row["drug_a"], row["drug_b"])]))[
            0
        ][2],
        axis=1,
    )
    unseen_combination_df["ant_resource_allocation_index"] = (
        unseen_combination_df.apply(
            lambda row: list(
                nx.resource_allocation_index(G_a, [(row["drug_a"], row["drug_b"])])
            )[0][2],
            axis=1,
        )
    )

    #######################################
    ### Persist train and test datasets ###

    # move compound names to index
    combination_df = combination_df.set_index(
        combination_df["drug_a"] + "__" + combination_df["drug_b"]
    ).drop(columns=["drug_a", "drug_b"])
    unseen_combination_df = unseen_combination_df.set_index(
        unseen_combination_df["drug_a"] + "__" + unseen_combination_df["drug_b"]
    ).drop(columns=["drug_a", "drug_b"])

    # replace label to integer format
    combination_df["synergy_label"] = combination_df["synergy_label"].replace(
        "synergistic", 1
    )
    combination_df["synergy_label"] = combination_df["synergy_label"].replace(
        "antagonistic", 0
    )

    combination_df.to_csv(train_df_path, sep="\t")
    unseen_combination_df.to_csv(test_df_path, sep="\t")


if __name__ == "__main__":
    main()
