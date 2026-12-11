"""scVarSim simulator: the model that generated the scVarSim 20261110 data.

This module is the 20261110 driver script
    20261110_GRCh38_scReadSim_OneCellType_NGS_10x_HumanLungCellLines_Splicing_Haplotype_ASE_
    CellTypeSpecificEditing_ClonalSomatic.py        (md5 a5557342b3914fd1d72e13b2ef3efe39)
turned into an importable function. The model is unchanged:

* the settings below are the 20261110 values;
* the helper functions (cell-type-specific editing, clone trees, clonal somatic mutations,
  molecule-level allele-specific expression) are copied verbatim from lines 178-1562 of
  that script;
* run() makes the same engine calls, in the same order and with the same arguments, as the
  script's main body. Only the input/output paths, chromosome, replicate index, read length
  and thread count are parameters, plus two switches the script hard-coded:
    - cts_fraction: the script made 10% of RNA editing sites cell-type specific. scVarSim
      defaults to 0 (every editing site is edited in every cell); pass 0.10 to reproduce
      the 20261110 data exactly.
    - somatic: the script always simulated somatic mutations. scVarSim skips that step when
      there is no somatic candidate site.

The engine (engine.py) is scEditSim_20240708.py (md5 09caacbe15637ec59f0ecf28f569a624) with one
change made on 2026-12-11: the log prefix of 12 print statements reads [scVarSim] instead of
[scEditSim] (md5 4668504a8551d6a0f60e47b8f3e0297e). On the same date, log and error messages of
this module were reworded (the scVarSim name; no COSMIC or coding/noncoding labels). The
simulation code is unchanged.
"""
import os
import sys
import glob
import warnings
from collections import defaultdict

import numpy as np
import pandas as pd

# The engine iterates reads with pandas .iterrows(); pandas 2.x then prints a FutureWarning
# for every read (gigabytes of log per chromosome). Hide it; it does not change any result.
warnings.filterwarnings("ignore", category=FutureWarning)

import scReadSim.Utility as Utility
import scReadSim.GenerateSyntheticCount as GenerateSyntheticCount
import scReadSim.scRNA_GenerateBAM as scRNA_GenerateBAM

from . import engine as scIsoSim   # frozen engine, under the name the driver used

#####################################################################
############## Model settings used for the 20261110 data #############
#####################################################################
# Seeds depend on the replicate index and are set in run():
#   CTS_SEED = SOMATIC_SEED = 2026 + 1000*(replicate-1);  ASE_SEED = 2023 + 1000*(replicate-1)
REP_SEED_OFFSET = 0
CTS_SEED = 2026 + REP_SEED_OFFSET
SOMATIC_SEED = 2026 + REP_SEED_OFFSET
ASE_SEED = 2023 + REP_SEED_OFFSET

# ---- Cell-type-specific RNA editing ---------------------------------------------------
CTS_FRACTION = 0.10   # 20261110 value. run() takes cts_fraction (scVarSim default 0).
CTS_WEIGHT_BY_CELLTYPE_SIZE = False

# ---- Clonal-lineage somatic mutations -------------------------------------------------
SOMATIC_CLONAL          = True
SOMATIC_MODEL           = "phylo"      # "phylo" | "depth-uniform"
PHYLO_N_LEAVES          = 8      # beta-splitting leaves -> 2*N-1 clones incl. internal
PHYLO_BETA              = 0.0    # Aldous beta: 0 = Yule, -1.5 = PDA, large = balanced
PHYLO_DIRICHLET_ALPHA   = 1.0    # clone fractions F ~ Dirichlet(alpha); 1.0 = uniform simplex
PHYLO_BRANCH_MEAN       = 1.0    # Exponential branch-length mean
PHYLO_MIN_SITE_READS    = 1      # a site is "expressed" at >=this many reads in the sample
PHYLO_REQUIRE_ALT_READS = 1      # each mutation must give >=1 alt read from its own clade
PHYLO_CANDIDATE_POOL    = 40000  # positions screened per chromosome to fill the quotas
PHYLO_PER_CELLTYPE      = True   # every cell population gets its own clone tree
PHYLO_LEAVES_SCALE      = 20
PHYLO_LEAVES_MIN        = 3
PHYLO_LEAVES_MAX        = 8
N_SOMATIC_CODING        = 200    # coding somatic SNVs per chromosome
N_SOMATIC_NONCODING     = 200    # noncoding somatic SNVs per chromosome (total 400 per chr)
# used only by the non-default "depth-uniform" model, kept for completeness
SOMATIC_MIN_ALT_READS   = 3
SOMATIC_MIN_PSEUDOBULK  = 10
CLONE_LAYERS_MIN        = 1
CLONE_LAYERS_MAX        = 5
CLONE_LAYERS_MODE       = "spread"
CLONE_BRANCHING         = 2
CLONE_MIN_CELLS         = 10
CLONE_DIRICHLET_ALPHA   = 2.0
SOMATIC_DEPTH_SAFETY    = 2.0

# ---- Other fixed settings of the 20261110 run (written inline in its main body) ------------
JITTER_SIZE = 5           # scRNA_GenerateBAMCoord_spliced(jitter_size=5)
MIN_EDIT, MAX_EDIT = 0.01, 0.99   # prepare_SNP_RED_list_phased: editing levels kept in [0.01, 0.99]
UMI_TAG = "UB:Z"
READ_LEN_20261110 = 96    # read length of the GM12878 input; run() uses the input's read length

#####################################################################
# The helper functions below are copied verbatim from lines 178-1562 of the 20261110
# driver. Do not edit them.
#####################################################################

#####################################################################
############### Cell-type-specific RNA editing helper ###############
#####################################################################
# Implemented HERE rather than in scEditSim_20240708.py so the simulation engine stays
# frozen (byte-for-byte reproducible with every earlier run).
#
# Where it hooks in: prepare_editing_parallel_spliced_ASE writes read_editing_positions.csv
# with one row per (read, overlapping site) and a BINARY editing_level (1 = this read carries
# the edit, 0 = it does not; the Bernoulli draw already used the site's DARNED level).
# mutate_fastq_sequences_parallel later mutates a base only when that flag is 1
# (_edit_draw(...) <= editing_level), so forcing the flag to 0 for reads whose cell is NOT
# of the site's assigned cell type makes the site invisible outside that cell type while the
# reads still count as covered/unedited -- exactly the signature of cell-type-specific editing.
#
# Runs AFTER prepare_editing_parallel_spliced_ASE and BEFORE
# introduce_somatic_mutations_cosmic / process_indels_in_reads_spliced, so the masked
# positions still get indel-shifted and applied by the existing machinery.
def make_editing_sites_celltype_specific(outdirectory, fraction=0.10, seed=2026,
                                         weight_by_celltype_size=False, chunksize=2000000,
                                         editing_sites_file="RNA_editing_sites_levels.txt",
                                         celltype_file="synthetic_cell_barcode.txt.withSynthCluster",
                                         editing_pos_file="read_editing_positions.csv",
                                         out_file="celltype_specific_editing_sites.txt"):
    """Make a random `fraction` of the RNA editing sites cell-type specific.

    One cell type is drawn at random per selected site (uniformly, or proportional to
    cluster size when weight_by_celltype_size=True); every read from a different cell type
    has its editing flag forced to 0 at that site. Sites are picked per genomic
    (Region, Position), so a position listed on both strands stays consistent.

    Rewrites read_editing_positions.csv in place (atomically) and writes the ground-truth
    table `celltype_specific_editing_sites.txt`. Sites absent from that table are
    ubiquitous, i.e. untouched. Every other pipeline output keeps its exact format.
    """
    rng = np.random.RandomState(seed)
    sites_path   = os.path.join(outdirectory, editing_sites_file)
    ct_path      = os.path.join(outdirectory, celltype_file)
    editpos_path = os.path.join(outdirectory, editing_pos_file)

    # ---- 1. cell barcode -> cell type ----------------------------------------------
    ct_df = pd.read_csv(ct_path, sep='\t', header=None, names=['barcode', 'celltype'], dtype=str)
    barcode_celltype = dict(zip(ct_df['barcode'], ct_df['celltype']))
    celltypes = sorted(ct_df['celltype'].unique())
    cells_per_celltype = ct_df['celltype'].value_counts().to_dict()

    # ---- 2. choose the cell-type-specific sites and their cell types ----------------
    sites_df = pd.read_csv(sites_path, sep='\t')
    # last column is the tissue editing level (e.g. 'Lung'), same rename the engine does
    sites_df = sites_df.rename(columns={sites_df.columns[-1]: 'editing_level'})
    sites_df['Position'] = sites_df['Position'].astype(int)
    uniq = sites_df[['Region', 'Position']].drop_duplicates().reset_index(drop=True)
    n_cts = int(round(fraction * len(uniq)))
    picked = np.sort(rng.choice(len(uniq), size=n_cts, replace=False))
    chosen = uniq.iloc[picked].reset_index(drop=True)
    if weight_by_celltype_size:
        w = np.array([cells_per_celltype[c] for c in celltypes], dtype=float)
        draw = rng.choice(len(celltypes), size=n_cts, p=w / w.sum())
    else:
        draw = rng.randint(0, len(celltypes), size=n_cts)
    chosen['celltype'] = [celltypes[i] for i in draw]
    cts_map = {"%s:%d" % (r, p): c
               for r, p, c in zip(chosen['Region'].astype(str), chosen['Position'], chosen['celltype'])}
    print("[cts-editing] %d/%d RNA editing sites (%.1f%%) made cell-type specific across %d cell types (%s draw)"
          % (n_cts, len(uniq), 100.0 * n_cts / max(1, len(uniq)), len(celltypes),
             "size-weighted" if weight_by_celltype_size else "uniform"))
    print("[cts-editing] sites per cell type: %s"
          % dict(chosen['celltype'].value_counts().sort_index()))

    # ---- 3. stream read_editing_positions.csv, masking non-matching cell types ------
    # Everything is read/written as raw strings so untouched rows come out byte-identical.
    stats = defaultdict(lambda: [0, 0, 0, 0])   # key -> [covering, in_celltype, edited_before, edited_after]
    unknown_barcodes = set()
    n_rows_silenced = 0   # rows whose editing flag actually flipped 1 -> 0
    tmp_path = editpos_path + ".cts.tmp"
    with open(tmp_path, 'w') as out:
        header_written = False
        for chunk in pd.read_csv(editpos_path, chunksize=chunksize, dtype=str,
                                 keep_default_na=False, na_filter=False):
            key = chunk['Region'] + ':' + chunk['Position_genome']
            site_ct = key.map(cts_map)
            hit = ((chunk['category'] == 'RNA_editing') & site_ct.notna()).to_numpy()
            if hit.any():
                hit_idx  = chunk.index[hit]
                site_ct_h = site_ct[hit_idx]
                read_ct   = chunk.loc[hit_idx, 'read_name'].str.slice(0, 16).map(barcode_celltype)
                unknown_barcodes.update(chunk.loc[hit_idx, 'read_name'][read_ct.isna()].str.slice(0, 16))
                in_ct = site_ct_h.eq(read_ct).to_numpy()
                # ground-truth bookkeeping over reads that actually carry the site (include == 'T')
                covering = (chunk.loc[hit_idx, 'include'] == 'T').to_numpy()
                edited   = (chunk.loc[hit_idx, 'editing_level'] == '1').to_numpy()
                agg = pd.DataFrame({'key': key[hit_idx].to_numpy(),
                                    'covering': covering.astype(int),
                                    'in_celltype': (covering & in_ct).astype(int),
                                    'edited_before': edited.astype(int),
                                    'edited_after': (edited & in_ct).astype(int)}).groupby('key').sum()
                for k, row in agg.iterrows():
                    s = stats[k]
                    s[0] += int(row['covering']);      s[1] += int(row['in_celltype'])
                    s[2] += int(row['edited_before']); s[3] += int(row['edited_after'])
                # mask: reads from any other cell type never show the edit
                off = ~in_ct
                chunk.loc[hit_idx[off], 'editing_level'] = '0'
                n_rows_silenced += int((edited & off).sum())
            chunk.to_csv(out, index=False, header=not header_written)
            header_written = True
    if unknown_barcodes:
        os.remove(tmp_path)   # leave the original intact rather than a half-masked copy
        raise RuntimeError("[cts-editing] %d read barcodes absent from %s (e.g. %s)"
                           % (len(unknown_barcodes), celltype_file, sorted(unknown_barcodes)[:3]))
    os.replace(tmp_path, editpos_path)
    print("[cts-editing] silenced %d edited read-site rows in %s (reads outside the site's cell type)"
          % (n_rows_silenced, editing_pos_file))

    # ---- 4. ground truth ------------------------------------------------------------
    meta = sites_df.groupby(['Region', 'Position']).agg(
        Ref=('Ref', 'first'), Ed=('Ed', 'first'),
        Strand=('Strand', lambda s: ','.join(sorted(set(s)))),
        input_editing_level=('editing_level', 'max'),
        n_site_entries=('Position', 'size')).reset_index()
    gt = chosen.merge(meta, on=['Region', 'Position'], how='left')
    keys = gt['Region'].astype(str) + ':' + gt['Position'].astype(str)
    gt['n_cells_in_celltype']   = gt['celltype'].map(cells_per_celltype).fillna(0).astype(int)
    gt['n_reads_covering']      = [stats[k][0] for k in keys]
    gt['n_reads_in_celltype']   = [stats[k][1] for k in keys]
    gt['n_reads_edited_before'] = [stats[k][2] for k in keys]
    gt['n_reads_edited_after']  = [stats[k][3] for k in keys]
    gt = gt[['Region', 'Position', 'Ref', 'Ed', 'Strand', 'input_editing_level', 'n_site_entries',
             'celltype', 'n_cells_in_celltype', 'n_reads_covering', 'n_reads_in_celltype',
             'n_reads_edited_before', 'n_reads_edited_after']]
    gt_path = os.path.join(outdirectory, out_file)
    gt.to_csv(gt_path, sep='\t', index=False)
    print("[cts-editing] %d/%d selected sites still carry >=1 edited read after masking"
          % (int((gt['n_reads_edited_after'] > 0).sum()), len(gt)))
    print("[cts-editing] wrote ground truth to %s" % gt_path)


#####################################################################
############### Clonal-lineage somatic mutations ####################
#####################################################################
# Implemented HERE rather than in scEditSim_20240708.py so the simulation engine stays
# frozen (byte-for-byte reproducible with every earlier run). Only read-only engine
# helpers are reused: _load_cosmic_snvs, _parse_bed12_blocks, _genomic_pos_to_read_pos,
# get_complement.
#
# MODEL (replaces introduce_somatic_mutations_cosmic's unstructured carrier sampling)
# -----------------------------------------------------------------------------------
# 1. CLONE TREES. Every Louvain cluster ("cell type") gets its OWN clonal lineage tree:
#    a balanced tree with CLONE_BRANCHING children per internal node and
#    T ~ U{CLONE_LAYERS_MIN..CLONE_LAYERS_MAX} LAYERS counting the root, i.e. maximum
#    depth L = T-1. L is capped so the tree never has more nodes than
#    n_cells_in_cluster // MIN_CELLS_PER_CLONE, so small clusters get shallow trees
#    (T=1 simply means that cluster has no subclonal structure).
# 2. CELLS SIT ON EVERY NODE, root included (ancestral clones persist). Each node is
#    first given MIN_CELLS_PER_CLONE cells, then the cluster's remaining cells are
#    spread over the nodes with a Dirichlet(DIRICHLET_ALPHA)/multinomial draw -- clone
#    sizes are random but every clone is viable.
# 3. MUTATIONS ARISE ON A NODE AND ARE INHERITED. A mutation placed on node v is carried
#    by every cell in subtree(v) = v's own cells plus all descendants' cells. Root-level
#    mutations are clonal within the cluster; leaf-level mutations are rare subclonal
#    events. The N_CODING + N_NONCODING mutations per chromosome are allocated to
#    clusters proportionally to cluster size, and WITHIN a cluster spread UNIFORMLY OVER
#    DEPTH LEVELS 0..L (round-robin), covering the whole clonal -> subclonal spectrum
#    instead of piling up at the deep, rare end.
# 4. COVERAGE IS GUARANTEED. A mutation is only placed at a COSMIC site where the target
#    clone's own cells contribute >= MIN_ALT_READS allele-0 reads. Since a subtree
#    holding a fraction f of all cells only sees ~f of a site's reads, each target is
#    matched to candidate sites with pseudobulk depth
#        D_req = DEPTH_SAFETY * MIN_ALT_READS / (f * allele0_fraction)
#    If no candidate at the target node clears the bar, the mutation moves UP the lineage
#    one node at a time (bigger subtree -> smaller D_req) until it fits, so the full
#    requested count is always placed; requested-vs-realized depths are both reported.
#
# Everything downstream is untouched: rows are appended to read_editing_positions.csv in
# the engine's exact 11-column format (category="somatic", include="T", editing_level=1,
# allelic="0", ref/alt in READ sense), so process_indels_in_reads_spliced shifts them and
# mutate_fastq_sequences_parallel applies them exactly as for the unstructured model.
import subprocess
import pysam


INDEL_LOG_COLUMNS = ("read_name,sequence,original_length,new_length,strand,indel_pos,indel_type,"
                     "indel_shift,indel_genome_pos,indel_chrom,indel_ref,indel_alt,"
                     "num_original_reads_covering")


def ensure_indel_log_header(path):
    """Give the engine's log of introduced indels its header when no indel reached a read.

    Added for scVarSim (not in the 20261110 driver): the engine then writes a file without
    columns, on which its own output_vcf_from_csvs stops (pandas EmptyDataError). This happens
    when the indel list is empty or when no read of the right haplotype covers an indel. A
    header-only file is read as an empty table; files with records are left unchanged.
    """
    if os.path.exists(path):
        with open(path) as fh:
            if fh.readline().strip():
                return
    with open(path, "w") as fh:
        fh.write(INDEL_LOG_COLUMNS + "\n")


def load_somatic_snvs(vcf, chrom):
    """scIsoSim._load_cosmic_snvs(vcf, chrom), or an empty table when the VCF has no records.

    Added for scVarSim (not in the 20261110 driver): the engine extracts the SNVs with
    `grep -v '^#'` under `set -o pipefail`, which fails on a VCF without records, e.g. a somatic
    class (coding or noncoding) with no candidate. Results are unchanged for non-empty files.
    """
    import gzip
    with (gzip.open(vcf, "rt") if vcf.endswith(".gz") else open(vcf)) as fh:
        if not any(not line.startswith("#") for line in fh):
            return pd.DataFrame({"chrom": pd.Series(dtype=str), "pos": pd.Series(dtype=int),
                                 "ref": pd.Series(dtype=str), "alt": pd.Series(dtype=str)})
    return scIsoSim._load_cosmic_snvs(vcf, chrom)


def build_clone_trees(outdirectory, celltype_file="synthetic_cell_barcode.txt.withSynthCluster",
                      layers_min=1, layers_max=5, branching=2, min_cells_per_clone=10,
                      dirichlet_alpha=2.0, layers_mode="spread", seed=2026,
                      tree_out="clone_tree.txt", assign_out="cell_clone_assignment.txt"):
    """Build one clonal lineage tree per Louvain cluster and assign every cell to a node.

    layers_mode : "spread" (default) assigns layer counts monotonically from layers_max down
    to layers_min across cell types ordered by DECREASING size, so (a) the whole requested
    1..layers_max range is actually realized rather than left to an 8-draw lottery, and
    (b) the deepest (rarest) clones live in the clusters that have the read coverage to
    support them. "random" draws U{layers_min..layers_max} independently per cell type.
    Either way the count is capped by how many viable clones the cluster's cells allow.

    Returns (trees, cell_clone, n_total_cells) where trees[celltype] holds the node list,
    parent/depth/children maps, the cells sitting on each node and each node's subtree
    cell set. Also writes clone_tree.txt and cell_clone_assignment.txt (ground truth).
    """
    rng = np.random.RandomState(seed)
    ct_df = pd.read_csv(os.path.join(outdirectory, celltype_file), sep='\t', header=None,
                        names=['barcode', 'celltype'], dtype=str)
    n_total_cells = len(ct_df)
    sizes_by_ct = ct_df['celltype'].value_counts()
    celltypes = list(sizes_by_ct.sort_values(ascending=False).index)
    if layers_mode == "spread":
        n_ct = len(celltypes)
        want_layers = {ct: (layers_max if n_ct == 1 else
                            int(round(layers_max - i * (layers_max - layers_min) / (n_ct - 1.0))))
                       for i, ct in enumerate(celltypes)}
    else:
        want_layers = {ct: int(rng.randint(layers_min, layers_max + 1)) for ct in celltypes}

    trees, cell_clone, tree_rows = {}, {}, []
    for ct in celltypes:
        cells = ct_df.loc[ct_df['celltype'] == ct, 'barcode'].tolist()
        rng.shuffle(cells)
        n_c = len(cells)
        # --- tree shape: layers drawn at random, capped by how many viable clones fit ---
        max_nodes_allowed = max(1, n_c // max(1, min_cells_per_clone))
        L_bound, n_nodes_at = 0, 1
        while True:
            nxt = n_nodes_at + branching ** (L_bound + 1)
            if nxt > max_nodes_allowed:
                break
            n_nodes_at = nxt
            L_bound += 1
        L = min(want_layers[ct] - 1, L_bound)
        # --- breadth-first node list ---
        nodes, parent, depth = [], {}, {}
        children, by_depth = defaultdict(list), defaultdict(list)
        root = "%s_C0" % ct
        nodes.append(root); parent[root] = None; depth[root] = 0; by_depth[0].append(root)
        counter, frontier = 1, [root]
        for d in range(1, L + 1):
            nxt_frontier = []
            for p in frontier:
                for _ in range(branching):
                    cid = "%s_C%d" % (ct, counter); counter += 1
                    nodes.append(cid); parent[cid] = p; depth[cid] = d
                    children[p].append(cid); by_depth[d].append(cid)
                    nxt_frontier.append(cid)
            frontier = nxt_frontier
        # --- cells per clone: viability floor + random Dirichlet remainder -------------
        n_nodes = len(nodes)
        floor = min(min_cells_per_clone, n_c // n_nodes) if n_nodes > 1 else n_c
        remainder = n_c - floor * n_nodes
        p = rng.dirichlet(dirichlet_alpha * np.ones(n_nodes))
        extra = rng.multinomial(remainder, p) if remainder > 0 else np.zeros(n_nodes, dtype=int)
        sizes = np.full(n_nodes, floor, dtype=int) + extra
        sizes[-1] += n_c - int(sizes.sum())          # absorb rounding slack
        own_cells, k = {}, 0
        for cid, sz in zip(nodes, sizes):
            own_cells[cid] = cells[k:k + int(sz)]
            k += int(sz)
            for cb in own_cells[cid]:
                cell_clone[cb] = cid
        # --- subtree cell sets (children before parents) ------------------------------
        subtree_cells = {}
        for cid in reversed(nodes):
            s = set(own_cells[cid])
            for ch in children[cid]:
                s |= subtree_cells[ch]
            subtree_cells[cid] = s
        trees[ct] = {'max_depth': L, 'nodes': nodes, 'parent': parent, 'depth': depth,
                     'children': dict(children), 'by_depth': dict(by_depth),
                     'own_cells': own_cells, 'subtree_cells': subtree_cells}
        for cid in nodes:
            tree_rows.append({'celltype': ct, 'clone_id': cid,
                              'parent_clone_id': parent[cid] if parent[cid] else "NA",
                              'depth': depth[cid], 'n_layers_in_celltype': L + 1,
                              'n_cells_own': len(own_cells[cid]),
                              'n_cells_subtree': len(subtree_cells[cid]),
                              'frac_cells_of_celltype': len(subtree_cells[cid]) / float(n_c),
                              'frac_cells_of_all': len(subtree_cells[cid]) / float(n_total_cells)})
        print("[clonal-somatic] celltype %s: %d cells -> %d layer(s), %d clone(s), "
              "clone sizes %d-%d cells" % (ct, n_c, L + 1, n_nodes,
                                           int(sizes.min()), int(sizes.max())))

    pd.DataFrame(tree_rows).to_csv(os.path.join(outdirectory, tree_out), sep='\t', index=False)
    asg = ct_df.copy()
    asg['clone_id'] = asg['barcode'].map(cell_clone)

    def _lineage(c):
        tr = trees[c.rsplit('_C', 1)[0]]
        path, cur = [], c
        while cur is not None:
            path.append(cur); cur = tr['parent'][cur]
        return ">".join(reversed(path))
    asg['clone_depth'] = asg['clone_id'].map(lambda c: trees[c.rsplit('_C', 1)[0]]['depth'][c])
    asg['lineage_root_to_clone'] = asg['clone_id'].map(_lineage)
    asg.to_csv(os.path.join(outdirectory, assign_out), sep='\t', index=False)
    print("[clonal-somatic] wrote %s (%d clones over %d cell types) and %s (%d cells)"
          % (tree_out, len(tree_rows), len(celltypes), assign_out, n_total_cells))
    return trees, cell_clone, n_total_cells


def introduce_somatic_mutations_clonal(outdirectory, BED_filename_combined_pre, referenceGenome_file,
                                       cosmic_coding_vcf, cosmic_noncoding_vcf, chrom,
                                       n_coding=200, n_noncoding=200,
                                       min_alt_reads=3, min_pseudobulk_reads=10,
                                       layers_min=1, layers_max=5, branching=2,
                                       min_cells_per_clone=10, dirichlet_alpha=2.0,
                                       layers_mode="spread",
                                       depth_safety=2.0, oversample_node=4, oversample_ancestor=2,
                                       seed=2026, bedtools_path=None, keep_tmp=False):
    """Clone-structured somatic SNVs injected into read_editing_positions.csv.

    MUST run after assign_read_alleles_ASE + prepare_editing_parallel_spliced_ASE and
    BEFORE process_indels_in_reads_spliced -- the same slot as the engine's
    introduce_somatic_mutations_cosmic, which this replaces. See the block comment above.
    """
    import shutil
    rng = np.random.RandomState(seed)
    if bedtools_path is None:
        bedtools_path = shutil.which("bedtools") or "/u/home/w/weijian/.conda/envs/scIsoSim/bin/bedtools"

    bed12_path   = "%s/%s.read.bed12" % (outdirectory, BED_filename_combined_pre)
    alleles_path = "%s/%s.read_alleles.txt" % (outdirectory, BED_filename_combined_pre)
    editpos_path = "%s/read_editing_positions.csv" % outdirectory
    ratio_path   = "%s/feature_allelic_ratios.txt" % outdirectory
    snp_path     = "%s/SNPs.txt" % outdirectory
    indel_path   = "%s/indels.txt" % outdirectory

    # ---- 1. clone trees -------------------------------------------------------------
    trees, cell_clone, n_total_cells = build_clone_trees(
        outdirectory, layers_min=layers_min, layers_max=layers_max, branching=branching,
        min_cells_per_clone=min_cells_per_clone, dirichlet_alpha=dirichlet_alpha,
        layers_mode=layers_mode, seed=seed)

    # cell x clone subtree-membership matrix, so "is this read's cell inside subtree(v)?"
    # becomes one vectorised lookup instead of a per-row set test.
    clone_g, g_list = {}, []
    for ct in sorted(trees):
        for cid in trees[ct]['nodes']:
            clone_g[cid] = len(g_list); g_list.append(cid)
    barcodes = sorted(cell_clone)
    cell_index = {cb: i for i, cb in enumerate(barcodes)}
    in_subtree = np.zeros((len(barcodes), len(g_list)), dtype=bool)
    for cb, cid in cell_clone.items():
        tr = trees[cid.rsplit('_C', 1)[0]]
        cur = cid
        while cur is not None:
            in_subtree[cell_index[cb], clone_g[cur]] = True
            cur = tr['parent'][cur]

    # ---- 2. allele-0 BED12 + feature allelic ratios ---------------------------------
    # A somatic SNV sits on haplotype 0, so only allele-0 reads can carry it. Rather than
    # testing every intersect row against a 19M-name Python set, the BED12 is filtered to
    # allele-0 reads ONCE with awk; the big -wa -wb intersect then only ever emits carrier
    # candidates (and is ~half the size). The -c depth pass below still uses the FULL
    # BED12 so `pseudobulk_depth` keeps the same meaning as in the unstructured model.
    a0_names  = "%s/_clsom_allele0_names.txt" % outdirectory
    bed12_a0  = "%s/_clsom_allele0.read.bed12" % outdirectory
    subprocess.run("set -o pipefail; awk -F'\\t' 'NR>1 && $2==0 {print $1}' %s > %s"
                   % (alleles_path, a0_names), shell=True, executable="/bin/bash", check=True)
    n_a0  = int(subprocess.run("wc -l < %s" % a0_names, shell=True, executable="/bin/bash",
                               check=True, capture_output=True, text=True).stdout.split()[0])
    n_all = int(subprocess.run("wc -l < %s" % bed12_path, shell=True, executable="/bin/bash",
                               check=True, capture_output=True, text=True).stdout.split()[0])
    allele0_frac = n_a0 / float(n_all)
    subprocess.run("set -o pipefail; awk -F'\\t' 'NR==FNR{a[$1];next} ($4 in a)' %s %s > %s"
                   % (a0_names, bed12_path, bed12_a0),
                   shell=True, executable="/bin/bash", check=True)
    print("[clonal-somatic] allele-0 reads: %d / %d (%.3f) -> %s"
          % (n_a0, n_all, allele0_frac, os.path.basename(bed12_a0)))
    if not keep_tmp:
        try:
            os.remove(a0_names)           # consumed; bed12_a0 is all we need from here on
        except OSError:
            pass
    fr_df = pd.read_csv(ratio_path, sep='\t')
    feature_ratio = dict(zip(fr_df['feature'].astype(str), fr_df['ratio'].astype(float)))

    # ---- 3. germline / editing exclusions (identical to the engine) ------------------
    excl = set()
    try:
        s = pd.read_csv(snp_path, sep='\t')
        excl.update(int(x) for x in s['Position'].tolist())
    except Exception:
        pass
    try:
        i = pd.read_csv(indel_path, sep='\t')
        for _, rr in i.iterrows():
            p0 = int(rr['pos']); ln = max(1, len(str(rr['ref'])))
            excl.update(range(p0, p0 + ln))
    except Exception:
        pass
    try:
        red = pd.read_csv("%s/RNA_editing_sites_levels.txt" % outdirectory, sep='\t')
        excl.update(int(x) for x in red['Position'].tolist())
    except Exception:
        pass

    # ---- 4. COSMIC candidate pool with per-site pseudobulk depth ---------------------
    reference = pysam.FastaFile(referenceGenome_file)
    chrom_seq = reference.fetch(chrom).upper()      # one fetch, then O(1) REF checks
    reference.close()

    def covered_pool(cosmic_vcf, tag):
        snv = load_somatic_snvs(cosmic_vcf, chrom).drop_duplicates(subset=['pos'])
        snv = snv[~snv['pos'].isin(excl)].copy()
        snv = snv[(snv['pos'] >= 1) & (snv['pos'] <= len(chrom_seq))].copy()
        refbase = np.array([chrom_seq[p - 1] for p in snv['pos'].to_numpy()])
        snv = snv[refbase == snv['ref'].str.upper().to_numpy()].copy()
        snv['start'] = snv['pos'] - 1
        cand_bed = "%s/_clsom_cand_%s.bed" % (outdirectory, tag)
        snv[['chrom', 'start', 'pos', 'ref', 'alt']].sort_values(['chrom', 'start']).to_csv(
            cand_bed, sep='\t', header=False, index=False)
        cov_bed = "%s/_clsom_cov_%s.bed" % (outdirectory, tag)
        cmd = ("set -o pipefail; %s intersect -a %s -b %s -split -sorted -c "
               "| awk -F'\\t' '$6>=%d' > %s"
               % (bedtools_path, cand_bed, bed12_path, min_pseudobulk_reads, cov_bed))
        subprocess.run(cmd, shell=True, executable="/bin/bash", check=True)
        try:
            cov = pd.read_csv(cov_bed, sep='\t', header=None,
                              names=['chrom', 'start', 'pos', 'ref', 'alt', 'depth'])
        except pd.errors.EmptyDataError:
            cov = pd.DataFrame(columns=['chrom', 'start', 'pos', 'ref', 'alt', 'depth'])
        if not keep_tmp:
            for f in (cand_bed, cov_bed):
                try:
                    os.remove(f)
                except OSError:
                    pass
        cov['class'] = tag
        return cov.reset_index(drop=True)

    pools = {"coding": covered_pool(cosmic_coding_vcf, "coding"),
             "noncoding": covered_pool(cosmic_noncoding_vcf, "noncoding")}
    for k, v in pools.items():
        if len(v):
            q = np.percentile(v['depth'], [50, 90, 99])
            print("[clonal-somatic] %s candidates (depth>=%d): %d  "
                  "(depth median=%d q90=%d q99=%d max=%d)"
                  % (k, min_pseudobulk_reads, len(v), q[0], q[1], q[2], v['depth'].max()))
        else:
            print("[clonal-somatic] %s candidates: 0" % k)
    if all(len(v) == 0 for v in pools.values()):
        raise RuntimeError("[clonal-somatic] no covered somatic candidates; nothing to place.")

    # ---- 5. allocate the mutations to (class, celltype, clone) targets ---------------
    cells_per_ct = {ct: len(trees[ct]['subtree_cells']["%s_C0" % ct]) for ct in trees}
    cts = sorted(trees.keys(), key=lambda c: -cells_per_ct[c])

    def allocate(n):
        """Largest-remainder split of n over cell types, proportional to cluster size,
        with >=1 per cell type whenever n allows."""
        w = np.array([cells_per_ct[c] for c in cts], dtype=float)
        raw = n * w / w.sum()
        base = np.floor(raw).astype(int)
        if n >= len(cts):
            base = np.maximum(base, 1)
        while base.sum() > n:
            base[int(np.argmax(base))] -= 1
        order = np.argsort(-(raw - np.floor(raw)))
        oi = 0
        while base.sum() < n:
            base[order[oi % len(order)]] += 1
            oi += 1
        return dict(zip(cts, base.tolist()))

    targets = []
    for cls, n_cls in (("coding", n_coding), ("noncoding", n_noncoding)):
        if len(pools[cls]) == 0:
            print("[clonal-somatic] WARNING: no %s candidates, skipping that class." % cls)
            continue
        for ct, m in allocate(n_cls).items():
            if m <= 0:
                continue
            tr = trees[ct]
            L = tr['max_depth']
            depths = (list(range(L + 1)) * int(np.ceil(m / float(L + 1))))[:m]
            rng.shuffle(depths)
            used_nodes = set()
            for d in depths:
                pool_nodes = [v for v in tr['by_depth'][d] if v not in used_nodes] \
                             or list(tr['by_depth'][d])
                v = str(rng.choice(pool_nodes))
                used_nodes.add(v)
                targets.append({'class': cls, 'celltype': ct, 'clone': v, 'req_depth': d})
    rng.shuffle(targets)
    for ti, t in enumerate(targets):
        t['idx'] = ti
    print("[clonal-somatic] %d targets (coding=%d noncoding=%d) over %d cell types; "
          "requested clone depths: %s"
          % (len(targets), sum(t['class'] == 'coding' for t in targets),
             sum(t['class'] == 'noncoding' for t in targets), len(cts),
             dict(sorted(pd.Series([t['req_depth'] for t in targets]).value_counts().items()))))

    # ---- 6. per-target candidate sites, depth-matched to the clone's cell fraction ----
    # Candidates are drawn without replacement across the whole run from the band
    # [D_req, 8*D_req] (widened if thin), so the few ultra-deep sites are not pulled in
    # needlessly. Each target also gets a couple of cheap fall-back candidates for every
    # ancestor clone, so the "move up the lineage" rescue needs no second bedtools pass.
    avail = {cls: pools[cls].sort_values('depth').reset_index(drop=True) for cls in pools}
    taken = {cls: np.zeros(len(avail[cls]), dtype=bool) for cls in pools}
    depth_arr = {cls: avail[cls]['depth'].to_numpy() for cls in pools}

    def draw_candidates(cls, d_req, k):
        dep, tk = depth_arr[cls], taken[cls]
        if len(dep) == 0:
            return []
        lo = int(np.searchsorted(dep, d_req, side='left'))
        if lo >= len(dep):
            lo = len(dep) - 1                   # nothing deep enough: take the deepest there is
        for mult in (8, 64, None):
            hi = len(dep) if mult is None else int(np.searchsorted(dep, d_req * mult, side='right'))
            hi = max(hi, lo + 1)
            idx = np.flatnonzero(~tk[lo:hi]) + lo
            if len(idx) >= k:
                pick = rng.choice(idx, size=k, replace=False)
                tk[pick] = True
                return [int(x) for x in pick]
        idx = np.flatnonzero(~tk[lo:]) + lo
        if len(idx) == 0:
            return []
        pick = rng.choice(idx, size=min(k, len(idx)), replace=False)
        tk[pick] = True
        return [int(x) for x in pick]

    def d_req_for(ct, clone):
        f = len(trees[ct]['subtree_cells'][clone]) / float(n_total_cells)
        return int(np.ceil(depth_safety * min_alt_reads / max(f * allele0_frac, 1e-9)))

    cand = []            # one row per candidate site offered to one target at one level
    for t in targets:
        tr = trees[t['celltype']]
        chain, cur = [], t['clone']
        while cur is not None:
            chain.append(cur); cur = tr['parent'][cur]
        t['chain'] = chain
        for lvl, clone in enumerate(chain):
            k = oversample_node if lvl == 0 else oversample_ancestor
            picks = draw_candidates(t['class'], d_req_for(t['celltype'], clone), k)
            for ri in picks:
                rr = avail[t['class']].iloc[ri]
                cand.append({'cand_id': len(cand), 'tidx': t['idx'], 'lvl': lvl, 'clone': clone,
                             'clone_g': clone_g[clone], 'chrom': str(rr['chrom']),
                             'start': int(rr['start']), 'pos': int(rr['pos']),
                             'ref': str(rr['ref']), 'alt': str(rr['alt']),
                             'depth': int(rr['depth']), 'class': t['class']})
    cand_df = pd.DataFrame(cand)
    if cand_df.empty:
        raise RuntimeError("[clonal-somatic] no candidate sites could be drawn.")
    print("[clonal-somatic] candidate buffer: %d (site,target,level) offers over %d distinct "
          "positions; total pseudobulk depth %.1fM reads"
          % (len(cand_df), cand_df['pos'].nunique(), cand_df['depth'].sum() / 1e6))

    buf_bed = "%s/_clsom_buf.bed" % outdirectory
    cand_df[['chrom', 'start', 'pos', 'cand_id']].sort_values(['chrom', 'start']).to_csv(
        buf_bed, sep='\t', header=False, index=False)
    isec = "%s/_clsom_buf_reads.txt" % outdirectory
    subprocess.run("set -o pipefail; %s intersect -a %s -b %s -split -sorted -wa -wb > %s"
                   % (bedtools_path, buf_bed, bed12_a0, isec),
                   shell=True, executable="/bin/bash", check=True)
    if not keep_tmp:
        try:
            os.remove(bed12_a0)           # 2.3 GB; the intersect output replaces it
        except OSError:
            pass

    # ---- 7. pass A: allele-0 carrier reads per candidate (vectorised) ----------------
    projA = "%s/_clsom_passA.txt" % outdirectory
    subprocess.run("awk -F'\\t' 'BEGIN{OFS=\"\\t\"}{print $4,$8}' %s > %s" % (isec, projA),
                   shell=True, executable="/bin/bash", check=True)
    cand_clone_g = cand_df['clone_g'].to_numpy()
    n_alt = np.zeros(len(cand_df), dtype=np.int64)
    n_rows_scanned = 0
    for chunk in pd.read_csv(projA, sep='\t', header=None, names=['cand_id', 'read'],
                             dtype={'cand_id': np.int64, 'read': str}, chunksize=8000000,
                             keep_default_na=False, na_filter=False):
        n_rows_scanned += len(chunk)
        cid = chunk['cand_id'].to_numpy()
        ci = chunk['read'].str.slice(0, 16).map(cell_index).to_numpy()
        ok = ~pd.isna(ci)
        cid, ci = cid[ok], ci[ok].astype(np.int64)
        if len(cid) == 0:
            continue
        inside = in_subtree[ci, cand_clone_g[cid]]
        if inside.any():
            n_alt += np.bincount(cid[inside], minlength=len(cand_df))
    cand_df['n_alt_reads'] = n_alt
    print("[clonal-somatic] pass A scanned %d intersect rows; %d/%d candidate offers reach "
          ">=%d allele-0 carrier reads"
          % (n_rows_scanned, int((n_alt >= min_alt_reads).sum()), len(cand_df), min_alt_reads))

    # ---- 8. match each target to the deepest clone whose site clears min_alt_reads ----
    by_target = {}
    for tidx, grp in cand_df.groupby('tidx'):
        by_target[int(tidx)] = grp
    selected, used_pos, realized_depth, moved_up = {}, set(), [], 0
    for t in targets:
        grp = by_target.get(t['idx'])
        if grp is None:
            print("[clonal-somatic] WARNING: target %d had no candidates." % t['idx'])
            continue
        placed = False
        for lvl in range(len(t['chain'])):
            sub = grp[(grp['lvl'] == lvl) & (grp['n_alt_reads'] >= min_alt_reads)]
            sub = sub[~sub['pos'].isin(used_pos)]
            if sub.empty:
                continue
            row = sub.iloc[int(rng.randint(0, len(sub)))]
            selected[int(row['cand_id'])] = {'target': t, 'clone': str(row['clone']),
                                             'lvl': lvl, 'pos': int(row['pos']),
                                             'ref': str(row['ref']), 'alt': str(row['alt']),
                                             'class': str(row['class']),
                                             'depth': int(row['depth']),
                                             'n_alt_reads': int(row['n_alt_reads'])}
            used_pos.add(int(row['pos']))
            realized_depth.append(trees[t['celltype']]['depth'][str(row['clone'])])
            moved_up += (lvl > 0)
            placed = True
            break
        if not placed:
            print("[clonal-somatic] WARNING: target %d (%s, clone %s, requested depth %d) "
                  "could not be placed at >=%d alt reads."
                  % (t['idx'], t['class'], t['clone'], t['req_depth'], min_alt_reads))
    print("[clonal-somatic] placed %d/%d mutations (%d moved up the lineage for coverage)"
          % (len(selected), len(targets), moved_up))
    print("[clonal-somatic] realized clone depths: %s"
          % dict(sorted(pd.Series(realized_depth).value_counts().items())))

    # ---- 9. pass B: emit the per-read somatic rows for the selected candidates --------
    keyfile = "%s/_clsom_keys.txt" % outdirectory
    with open(keyfile, 'w') as kf:
        for cid in sorted(selected):
            kf.write("%d\n" % cid)
    projB = "%s/_clsom_passB.txt" % outdirectory
    subprocess.run(("awk -F'\\t' 'BEGIN{OFS=\"\\t\"} NR==FNR{k[$1]=1; next} "
                    "($4 in k){print $4,$8,$6,$10,$15,$16}' %s %s > %s")
                   % (keyfile, isec, projB), shell=True, executable="/bin/bash", check=True)
    if not keep_tmp:
        for f in (isec, projA):           # projB holds everything still needed
            try:
                os.remove(f)
            except OSError:
                pass

    rows, carrier_cells, carrier_features = [], defaultdict(set), defaultdict(list)
    emitted = defaultdict(int)
    n_pass_b = 0
    for chunk in pd.read_csv(projB, sep='\t', header=None,
                             names=['cand_id', 'read', 'b_start', 'strand',
                                    'blockSizes', 'blockStarts'],
                             dtype=str, chunksize=2000000, keep_default_na=False, na_filter=False):
        n_pass_b += len(chunk)
        for cid_s, rn, bstart, strand, bsz, bst in chunk.itertuples(index=False):
            cid = int(cid_s)
            v = selected.get(cid)
            if v is None:
                continue
            ci = cell_index.get(rn[:16])
            if ci is None or not in_subtree[ci, clone_g[v['clone']]]:
                continue
            abs_blocks = scIsoSim._parse_bed12_blocks(int(bstart), bsz, bst)
            epos = scIsoSim._genomic_pos_to_read_pos(v['pos'], abs_blocks, strand)
            if epos is None:
                continue
            if strand == '+':
                ref_b, alt_b = v['ref'], v['alt']
            else:
                ref_b, alt_b = scIsoSim.get_complement(v['ref']), scIsoSim.get_complement(v['alt'])
            rows.append([rn, epos, ref_b, alt_b, 1, strand, chrom, v['pos'],
                         "somatic", "T", "0"])
            carrier_cells[cid].add(rn[:16])
            carrier_features[cid].append(rn.split(':')[2].split('#')[0])
            emitted[cid] += 1
    print("[clonal-somatic] pass B scanned %d rows -> %d somatic read-rows over %d sites"
          % (n_pass_b, len(rows), len(carrier_cells)))

    # ---- 10. ground truth -----------------------------------------------------------
    gt, carriers_long = [], []
    for cid, v in sorted(selected.items(), key=lambda kv: kv[1]['pos']):
        t = v['target']; ct = t['celltype']; tr = trees[ct]; clone = v['clone']
        feats = carrier_features.get(cid, [])
        feature = max(set(feats), key=feats.count) if feats else "NA"
        subtree = tr['subtree_cells'][clone]
        obs = carrier_cells.get(cid, set())
        mut_id = "%s:%d:%s>%s" % (chrom, v['pos'], v['ref'], v['alt'])
        gt.append({'chrom': chrom, 'pos': v['pos'], 'ref': v['ref'], 'alt': v['alt'],
                   'class': v['class'], 'feature': feature, 'allele': 0, 'celltype': ct,
                   'vaf_r': feature_ratio.get(feature, float('nan')),
                   'mutation_id': mut_id, 'clone_id': clone,
                   'clone_depth': tr['depth'][clone],
                   'n_layers_in_celltype': tr['max_depth'] + 1,
                   'requested_clone_depth': t['req_depth'], 'moved_up_levels': v['lvl'],
                   'n_cells_subtree': len(subtree),
                   'frac_cells_of_celltype': len(subtree) / float(cells_per_ct[ct]),
                   'frac_cells_of_all': len(subtree) / float(n_total_cells),
                   'n_cells_with_alt_reads': len(obs),
                   'n_alt_reads': int(emitted.get(cid, 0)),
                   'n_alt_reads_screened': v['n_alt_reads'],
                   'pseudobulk_depth': v['depth'],
                   'n_cells_realized': len(obs),                     # back-compat column
                   'cell_barcodes': ";".join(sorted(obs))})
        for cb in sorted(subtree):
            carriers_long.append((mut_id, cb, clone, tr['depth'][clone], ct,
                                  1 if cb in obs else 0))
    gt_df = pd.DataFrame(gt)
    gt_df.to_csv("%s/somatic_mutations_ground_truth.tsv" % outdirectory, sep='\t', index=False)
    pd.DataFrame(carriers_long, columns=['mutation_id', 'barcode', 'clone_id', 'clone_depth',
                                         'celltype', 'has_alt_reads']).to_csv(
        "%s/somatic_clone_carrier_cells.tsv" % outdirectory, sep='\t', index=False)
    with open("%s/somatic_mutations.vcf" % outdirectory, 'w') as vf:
        vf.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for g in gt:
            vf.write("%s\t%d\t.\t%s\t%s\t.\tPASS\tCLASS=%s;FEATURE=%s;CELLTYPE=%s;CLONE=%s;"
                     "CLONEDEPTH=%d;VAF=%.4f;NCELLS=%d;NCELLS_OBS=%d;NALT=%d\n"
                     % (g['chrom'], g['pos'], g['ref'], g['alt'], g['class'], g['feature'],
                        g['celltype'], g['clone_id'], g['clone_depth'],
                        0.0 if pd.isna(g['vaf_r']) else g['vaf_r'],
                        g['n_cells_subtree'], g['n_cells_with_alt_reads'], g['n_alt_reads']))
    if len(gt_df):
        print("[clonal-somatic] alt reads per mutation: min=%d median=%.0f mean=%.1f max=%d"
              % (gt_df['n_alt_reads'].min(), gt_df['n_alt_reads'].median(),
                 gt_df['n_alt_reads'].mean(), gt_df['n_alt_reads'].max()))
        print("[clonal-somatic] true carrier cells per mutation: min=%d median=%.0f max=%d"
              % (gt_df['n_cells_subtree'].min(), gt_df['n_cells_subtree'].median(),
                 gt_df['n_cells_subtree'].max()))
        print("[clonal-somatic] placed by class: %s" % dict(gt_df['class'].value_counts()))
        short = gt_df[gt_df['n_alt_reads'] < min_alt_reads]
        if len(short):
            print("[clonal-somatic] WARNING: %d site(s) ended below the %d-alt-read floor "
                  "(read-position mapping dropped reads): %s"
                  % (len(short), min_alt_reads, short['mutation_id'].tolist()[:5]))
        else:
            print("[clonal-somatic] all %d mutations carry >=%d alt reads."
                  % (len(gt_df), min_alt_reads))

    # ---- 11. append to read_editing_positions.csv -----------------------------------
    cols11 = ['read_name', 'edit_position', 'ref', 'alt', 'editing_level', 'strand',
              'Region', 'Position_genome', 'category', 'include', 'allelic']
    som_df = pd.DataFrame(rows, columns=cols11)
    base = pd.read_csv(editpos_path)
    pd.concat([base, som_df], ignore_index=True).to_csv(editpos_path, index=False)
    if not keep_tmp:
        for f in (buf_bed, isec, projA, projB, keyfile, a0_names, bed12_a0):
            try:
                os.remove(f)
            except OSError:
                pass
    print("[clonal-somatic] wrote somatic_mutations_ground_truth.tsv, somatic_mutations.vcf, "
          "somatic_clone_carrier_cells.tsv, clone_tree.txt, cell_clone_assignment.txt")


#####################################################################
######## Phylogenetic somatic model (SOMATIC_MODEL="phylo") #########
#####################################################################
# A literature-standard generative model, replacing the bespoke depth-uniform scheme.
# It belongs to the "random topology + parameterized distributions" family identified by
# Qu et al., Bioinform Adv 2024 (the third of three families, alongside coalescent and
# branching-process simulators). Every step below has a published precedent:
#
#  1. TOPOLOGY -- Aldous beta-splitting on PHYLO_N_LEAVES leaves. At a node subtending n
#     leaves, the left child gets i of them with probability
#         q_n(i)  ∝  Γ(i+β+1) Γ(n-i+β+1) / ( Γ(i+1) Γ(n-i+1) ),   i = 1..n-1
#     β = 0 is the Yule (birth-death) model -- the split is then uniform on i, which is the
#     defining property of Yule; β = -1.5 gives PDA; β -> ∞ approaches a balanced tree.
#     SimSCSnTree (Wang et al., Bioinformatics 2022) builds its cell lineage the same way:
#     "The Beta-splitting model is then followed from the root to the leaves in order to
#     generate the full binary tree."  The CLONES are all nodes, internal ones included,
#     so ancestral clones persist -- matching cardelino's perfect phylogeny "including a
#     base clone".
#
#  2. BRANCH LENGTHS -- Exponential(1) on every edge, including the TRUNK above the root
#     (so truncal mutations, carried by every cell, can occur). SimSCSnTree: "Edge lengths
#     are sampled from an exponential distribution."
#
#  3. CLONE SIZES -- clone fractions F ~ Dirichlet(α·1_K) over the K clones, then each cell
#     drawn Multinomial(F). This is cardelino's procedure verbatim (McCarthy et al., Nat
#     Methods 2020): "cells are generated whose genotypes are sampled from K clones
#     following a multinomial distribution parameterised by clonal fractions F"; Dirichlet
#     clone proportions are also what GeRnika samples at each split.
#
#  4. MUTATIONS PER BRANCH -- the M mutations are allocated over edges by Multinomial with
#     probability ∝ edge length, i.e. a Poisson process conditioned on exactly M per
#     chromosome. SimSCSnTree draws "the number of SNVs on each edge ... from a Poisson
#     distribution whose mean is the product of a user-specified SNV rate and the edge
#     length"; conditioning on the total keeps the 400/chr budget while preserving the
#     rate-times-length law.
#
#  5. POSITIONS -- drawn UNIFORMLY AT RANDOM from COSMIC sites that are expressed (>=1 read
#     in the sample), with no coverage conditioning. SimSCSnTree likewise selects "a genomic
#     position and an allele at that position ... uniformly at random". Resulting alt-read
#     counts are REPORTED, never enforced: a mutation in a lowly expressed gene or a small
#     clone legitimately ends up with few or zero alt reads, which is the dominant difficulty
#     of somatic calling from scRNA-seq and must not be designed away.
#
#  6. INFINITE SITES -- one mutation per position, no back-mutation, carriers = the clade
#     below the mutated edge. Standard (CellCoal's ISM; cardelino's perfect phylogeny).
#
# ONE TREE PER SAMPLE, not per Louvain cluster: GM12878 is an EBV-transformed lymphoblastoid
# line, so the clusters are expression states of one oligoclonal population. Clones therefore
# cut across expression clusters, which is exactly the setting cardelino assumes when it maps
# scRNA-seq cells onto a DNA-derived clonal tree.
from scipy.special import gammaln


def assign_read_alleles_ASE_molecule(outdirectory, read_bedfile_prename, allelic_ratio_rds,
                                    per_cell=False, seed=2023, cache_npy=None):
    """Haplotype per MOLECULE, not per read.

    Drop-in replacement for scIsoSim.assign_read_alleles_ASE. That function samples one
    allele-specific-expression ratio r per feature (correct) but then draws an INDEPENDENT
    Bernoulli(r) for every read (incorrect): reads sharing a (cell, UMI) are PCR duplicates
    of ONE mRNA molecule and must carry the same haplotype. Measured on the previous runs,
    58.9% of multi-read (cell, UMI, gene) groups were allelically mixed, which cannot occur
    in real data and is incoherent for any UMI-collapsing tool.

    Here the Bernoulli is drawn once per (cell, UMI, feature) molecule and every read of that
    molecule inherits it. Read names are {CB16}{UMI10}:CellNo{N}:{chrom_start_end}#{count},
    so the molecule key is the 26-character barcode+UMI prefix plus the feature.

    The per-feature ratio r keeps its meaning - the expected fraction of that feature's READS
    coming from haplotype 0 is still r - but the realised fraction is now over-dispersed
    relative to binomial, because reads are clustered within molecules. That over-dispersion
    is a property of real UMI data, not an artifact.

    Writes the same two files with the same columns as the engine version:
      <prename>.read_alleles.txt     read_name, allele
      feature_allelic_ratios.txt     feature[, cell], ratio, n_reads, n_allele0
    """
    rng = np.random.RandomState(seed)

    names = pd.read_csv("%s/%s.read.bed12" % (outdirectory, read_bedfile_prename),
                        sep="\t", header=None, usecols=[3], names=["read_name"],
                        dtype={"read_name": str})["read_name"]
    n_reads = len(names)

    # feature = third colon-field up to '#'; cell = first 16 chars; molecule = first 26 + feature
    feature = names.str.split(":").str[2].str.split("#").str[0]
    cell    = names.str.slice(0, 16)
    molecule = names.str.slice(0, 26) + "|" + feature

    # one ASE ratio per feature (or per feature x cell), exactly as the engine does
    grp_key = (feature + "|" + cell) if per_cell else feature
    gcodes, guniq = pd.factorize(grp_key, sort=False)
    pool = scIsoSim._load_allelic_ratio_pool(allelic_ratio_rds, cache_npy=cache_npy)
    gratio = np.asarray(pool, dtype=float)[rng.randint(0, len(pool), size=len(guniq))]

    # ONE Bernoulli per molecule, using that molecule's feature ratio
    mcodes, muniq = pd.factorize(molecule, sort=False)
    # The molecule key embeds the feature (and the cell), so every read of a molecule has
    # the same group code -- scatter-assign and let any read win.
    mol_gcode = np.empty(len(muniq), dtype=np.int64)
    mol_gcode[mcodes] = gcodes
    mol_ratio = gratio[mol_gcode]
    mol_allele = (rng.random_sample(len(muniq)) >= mol_ratio).astype(np.int8)   # 0 w.p. ratio
    alleles = mol_allele[mcodes]

    pd.DataFrame({"read_name": names, "allele": alleles}).to_csv(
        "%s/%s.read_alleles.txt" % (outdirectory, read_bedfile_prename), sep="\t", index=False)

    n_reads_g   = np.bincount(gcodes, minlength=len(guniq))
    n_allele0_g = np.bincount(gcodes, weights=(alleles == 0), minlength=len(guniq))
    rows = pd.DataFrame({"ratio": gratio, "n_reads": n_reads_g,
                         "n_allele0": n_allele0_g.astype(int)})
    if per_cell:
        parts = pd.Series(guniq).str.split("|", n=1, expand=True)
        rows.insert(0, "feature", parts[0]); rows.insert(1, "cell", parts[1])
    else:
        rows.insert(0, "feature", pd.Series(guniq).values)
    rows.to_csv("%s/feature_allelic_ratios.txt" % outdirectory, sep="\t", index=False)

    # verification: no molecule may carry both haplotypes
    mol_n   = np.bincount(mcodes, minlength=len(muniq))
    mol_a0  = np.bincount(mcodes, weights=(alleles == 0), minlength=len(muniq))
    multi   = mol_n > 1
    mixed   = int(np.sum(multi & (mol_a0 > 0) & (mol_a0 < mol_n)))
    print("[ASE] %d reads in %d molecules over %d features (%.2f reads/molecule)"
          % (n_reads, len(muniq), len(guniq), n_reads / float(len(muniq))))
    print("[ASE] multi-read molecules: %d; allelically MIXED: %d (must be 0)"
          % (int(multi.sum()), mixed))
    if mixed:
        raise RuntimeError("molecule-level allele assignment failed: %d mixed molecules" % mixed)
    print("[ASE] realised allele-0 read fraction %.4f (mean per-feature ratio %.4f)"
          % ((alleles == 0).mean(), gratio.mean()))


def _beta_split(n, beta, rng):
    """Aldous beta-splitting: how many of n leaves go to the left child (1..n-1)."""
    i = np.arange(1, n)
    logq = (gammaln(beta + 1 + i) + gammaln(beta + 1 + n - i)
            - gammaln(i + 1) - gammaln(n - i + 1))
    q = np.exp(logq - logq.max())
    return int(rng.choice(i, p=q / q.sum()))


def build_clone_tree_phylo(outdirectory, celltype_file="synthetic_cell_barcode.txt.withSynthCluster",
                           n_leaves=8, beta=0.0, dirichlet_alpha=1.0, branch_mean=1.0,
                           seed=2026, tree_out="clone_tree.txt",
                           assign_out="cell_clone_assignment.txt",
                           per_celltype=False, leaves_scale=20, leaves_min=3, leaves_max=8):
    """Beta-splitting clone tree + Dirichlet/multinomial cell assignment. See block comment.

    Returns (tree, cell_clone, n_total_cells) where tree holds nodes (breadth-first),
    parent/depth/children maps, each node's incoming branch length, the cells sitting on
    each node, and each node's subtree cell set.
    """
    rng = np.random.RandomState(seed)
    ct_df = pd.read_csv(os.path.join(outdirectory, celltype_file), sep='\t', header=None,
                        names=['barcode', 'celltype'], dtype=str)
    n_total_cells = len(ct_df)

    # ---- 0. one tree per cell cluster, or a single tree over every cell -------------
    if per_celltype:
        groups = [(str(ct), sub['barcode'].tolist())
                  for ct, sub in ct_df.groupby('celltype', sort=True)]
    else:
        groups = [("ALL", ct_df['barcode'].tolist())]

    nodes, parent, depth, children = [], {}, {}, defaultdict(list)
    blen, own_cells, cell_clone = {}, {}, {}
    Fmap, node_group, group_leaves, roots = {}, {}, {}, []

    for gname, gcells in groups:
        # ---- 1. beta-splitting topology (per cluster) -------------------------------
        if per_celltype:
            nl = int(np.clip(int(round(np.sqrt(len(gcells) / float(leaves_scale)))),
                             leaves_min, leaves_max))
        else:
            nl = int(n_leaves)
        group_leaves[gname] = nl
        g_nodes, counter = [], [0]

        def grow(n, par, d):
            cid = ("t%s_C%d" % (gname, counter[0])) if per_celltype else ("C%d" % counter[0])
            counter[0] += 1
            nodes.append(cid); g_nodes.append(cid)
            parent[cid] = par; depth[cid] = d; node_group[cid] = gname
            if par is not None:
                children[par].append(cid)
            if n >= 2:
                k = _beta_split(n, beta, rng)
                grow(k, cid, d + 1)
                grow(n - k, cid, d + 1)
            return cid
        groot = grow(nl, None, 0)
        roots.append(groot)

        # ---- 2. exponential branch lengths (each tree's root edge is its TRUNK) -----
        for cid in g_nodes:
            blen[cid] = float(rng.exponential(branch_mean))

        # ---- 3. clone fractions ~ Dirichlet, this cluster's cells ~ Multinomial(F) --
        Fg = rng.dirichlet(dirichlet_alpha * np.ones(len(g_nodes)))
        counts = rng.multinomial(len(gcells), Fg)
        gc = list(gcells); rng.shuffle(gc)
        k = 0
        for cid, c, fv in zip(g_nodes, counts, Fg):
            own_cells[cid] = gc[k:k + int(c)]
            k += int(c)
            Fmap[cid] = float(fv)
            for cb in own_cells[cid]:
                cell_clone[cb] = cid
        for cb in gc[k:]:                    # rounding slack -> this tree's root
            own_cells[groot].append(cb); cell_clone[cb] = groot

    K = len(nodes)
    root = roots[0]
    F = np.array([Fmap[c] for c in nodes], dtype=float)

    # ---- 4. subtree cell sets (children before parents) ------------------------------
    subtree = {}
    for cid in sorted(nodes, key=lambda c: -depth[c]):
        s = set(own_cells[cid])
        for ch in children[cid]:
            s |= subtree[ch]
        subtree[cid] = s

    tree = {'nodes': nodes, 'parent': parent, 'depth': depth, 'children': dict(children),
            'blen': blen, 'own_cells': own_cells, 'subtree_cells': subtree, 'root': root,
            'max_depth': max(depth.values()), 'F': dict(zip(nodes, F)),
            'roots': roots, 'node_group': node_group, 'group_leaves': group_leaves,
            'per_celltype': bool(per_celltype)}

    ct_of = dict(zip(ct_df['barcode'], ct_df['celltype']))
    rows = []
    for cid in nodes:
        cts = pd.Series([ct_of[b] for b in subtree[cid]]).value_counts()
        rows.append({'clone_id': cid, 'celltype_tree': node_group[cid],
                     'parent_clone_id': parent[cid] if parent[cid] else "NA",
                     'depth': depth[cid], 'branch_length': blen[cid],
                     'is_trunk': int(parent[cid] is None),
                     'n_children': len(children[cid]),
                     'clone_fraction_F': tree['F'][cid],
                     'n_cells_own': len(own_cells[cid]),
                     'n_cells_subtree': len(subtree[cid]),
                     'frac_cells_of_all': len(subtree[cid]) / float(n_total_cells),
                     'dominant_celltype': cts.index[0] if len(cts) else "NA",
                     'dominant_celltype_frac': float(cts.iloc[0] / cts.sum()) if len(cts) else 0.0})
    pd.DataFrame(rows).to_csv(os.path.join(outdirectory, tree_out), sep='\t', index=False)

    asg = ct_df.copy()
    asg['clone_id'] = asg['barcode'].map(cell_clone)
    asg['clone_depth'] = asg['clone_id'].map(depth)

    def lineage(c):
        path, cur = [], c
        while cur is not None:
            path.append(cur); cur = parent[cur]
        return ">".join(reversed(path))
    asg['lineage_root_to_clone'] = asg['clone_id'].map(lineage)
    asg.to_csv(os.path.join(outdirectory, assign_out), sep='\t', index=False)

    sizes = np.array([len(own_cells[c]) for c in nodes])
    if per_celltype:
        print("[phylo] per-cell-cluster forest: %d trees -> %d clones total (beta=%.2f)"
              % (len(groups), K, beta))
        for gname, gcells in groups:
            gn = [c for c in nodes if node_group[c] == gname]
            print("[phylo]   cluster %-4s %5d cells -> %d leaves, %2d clones, %5.1f cells/clone"
                  % (gname, len(gcells), group_leaves[gname], len(gn),
                     len(gcells) / float(len(gn))))
        spans = [len(set(ct_of[b] for b in subtree[c])) for c in nodes]
        print("[phylo]   cell clusters spanned per clone clade: min %d max %d (1 == confined)"
              % (min(spans), max(spans)))
    else:
        print("[phylo] beta-splitting tree: %d leaves -> %d clones, max depth %d (beta=%.2f)"
              % (n_leaves, K, tree['max_depth'], beta))
    print("[phylo] branch lengths: min %.3f median %.3f max %.3f (Exponential, mean %.1f)"
          % (min(blen.values()), np.median(list(blen.values())), max(blen.values()), branch_mean))
    print("[phylo] cells per clone (Dirichlet alpha=%.1f -> Multinomial): min %d median %d max %d"
          % (dirichlet_alpha, sizes.min(), int(np.median(sizes)), sizes.max()))
    print("[phylo] wrote %s and %s" % (tree_out, assign_out))
    return tree, cell_clone, n_total_cells


def introduce_somatic_mutations_phylo(outdirectory, BED_filename_combined_pre, referenceGenome_file,
                                      cosmic_coding_vcf, cosmic_noncoding_vcf, chrom,
                                      n_coding=200, n_noncoding=200, min_site_reads=1,
                                      require_alt_reads=1, candidate_pool=40000,
                                      per_celltype=False, leaves_scale=20,
                                      leaves_min=3, leaves_max=8,
                                      n_leaves=8, beta=0.0, dirichlet_alpha=1.0,
                                      branch_mean=1.0, seed=2026, bedtools_path=None,
                                      keep_tmp=False):
    """Phylogenetic somatic SNVs injected into read_editing_positions.csv.

    Runs in the same pipeline slot as the engine's introduce_somatic_mutations_cosmic.
    Coverage is measured and reported, NOT used to choose sites -- see the block comment.
    """
    import shutil
    rng = np.random.RandomState(seed + 1)          # tree uses `seed`; placement uses seed+1
    if bedtools_path is None:
        bedtools_path = shutil.which("bedtools") or "/u/home/w/weijian/.conda/envs/scIsoSim/bin/bedtools"

    bed12_path   = "%s/%s.read.bed12" % (outdirectory, BED_filename_combined_pre)
    alleles_path = "%s/%s.read_alleles.txt" % (outdirectory, BED_filename_combined_pre)
    editpos_path = "%s/read_editing_positions.csv" % outdirectory
    ratio_path   = "%s/feature_allelic_ratios.txt" % outdirectory

    # ---- 1. clone tree ---------------------------------------------------------------
    tree, cell_clone, n_total_cells = build_clone_tree_phylo(
        outdirectory, n_leaves=n_leaves, beta=beta, dirichlet_alpha=dirichlet_alpha,
        branch_mean=branch_mean, seed=seed, per_celltype=per_celltype,
        leaves_scale=leaves_scale, leaves_min=leaves_min, leaves_max=leaves_max)
    nodes, blen, subtree = tree['nodes'], tree['blen'], tree['subtree_cells']

    clone_g = {c: i for i, c in enumerate(nodes)}
    barcodes = sorted(cell_clone)
    cell_index = {b: i for i, b in enumerate(barcodes)}
    in_subtree = np.zeros((len(barcodes), len(nodes)), dtype=bool)
    for cb, cid in cell_clone.items():
        cur = cid
        while cur is not None:
            in_subtree[cell_index[cb], clone_g[cur]] = True
            cur = tree['parent'][cur]

    # ---- 2. allele-0 BED12 (a somatic SNV sits on haplotype 0) -----------------------
    a0_names = "%s/_phy_allele0_names.txt" % outdirectory
    bed12_a0 = "%s/_phy_allele0.read.bed12" % outdirectory
    subprocess.run("set -o pipefail; awk -F'\\t' 'NR>1 && $2==0 {print $1}' %s > %s"
                   % (alleles_path, a0_names), shell=True, executable="/bin/bash", check=True)
    subprocess.run("set -o pipefail; awk -F'\\t' 'NR==FNR{a[$1];next} ($4 in a)' %s %s > %s"
                   % (a0_names, bed12_path, bed12_a0),
                   shell=True, executable="/bin/bash", check=True)
    if not keep_tmp:
        try:
            os.remove(a0_names)
        except OSError:
            pass
    fr_df = pd.read_csv(ratio_path, sep='\t')
    feature_ratio = dict(zip(fr_df['feature'].astype(str), fr_df['ratio'].astype(float)))

    # ---- 3. germline / editing exclusions (infinite sites across variant classes) -----
    excl = set()
    for path, col in (("%s/SNPs.txt" % outdirectory, 'Position'),
                      ("%s/RNA_editing_sites_levels.txt" % outdirectory, 'Position')):
        try:
            excl.update(int(x) for x in pd.read_csv(path, sep='\t')[col].tolist())
        except Exception:
            pass
    try:
        i = pd.read_csv("%s/indels.txt" % outdirectory, sep='\t')
        for _, rr in i.iterrows():
            p0 = int(rr['pos']); excl.update(range(p0, p0 + max(1, len(str(rr['ref'])))))
    except Exception:
        pass

    # ---- 4. EXPRESSED COSMIC pool (>=min_site_reads), no coverage conditioning --------
    reference = pysam.FastaFile(referenceGenome_file)
    chrom_seq = reference.fetch(chrom).upper()
    reference.close()

    def expressed_pool(cosmic_vcf, tag):
        snv = load_somatic_snvs(cosmic_vcf, chrom).drop_duplicates(subset=['pos'])
        snv = snv[~snv['pos'].isin(excl)].copy()
        snv = snv[(snv['pos'] >= 1) & (snv['pos'] <= len(chrom_seq))].copy()
        refb = np.array([chrom_seq[p - 1] for p in snv['pos'].to_numpy()])
        snv = snv[refb == snv['ref'].str.upper().to_numpy()].copy()
        snv['start'] = snv['pos'] - 1
        cand = "%s/_phy_cand_%s.bed" % (outdirectory, tag)
        cov  = "%s/_phy_cov_%s.bed" % (outdirectory, tag)
        snv[['chrom', 'start', 'pos', 'ref', 'alt']].sort_values(['chrom', 'start']).to_csv(
            cand, sep='\t', header=False, index=False)
        subprocess.run("set -o pipefail; %s intersect -a %s -b %s -split -sorted -c "
                       "| awk -F'\\t' '$6>=%d' > %s"
                       % (bedtools_path, cand, bed12_path, min_site_reads, cov),
                       shell=True, executable="/bin/bash", check=True)
        try:
            out = pd.read_csv(cov, sep='\t', header=None,
                              names=['chrom', 'start', 'pos', 'ref', 'alt', 'depth'])
        except pd.errors.EmptyDataError:
            out = pd.DataFrame(columns=['chrom', 'start', 'pos', 'ref', 'alt', 'depth'])
        if not keep_tmp:
            for f in (cand, cov):
                try:
                    os.remove(f)
                except OSError:
                    pass
        out['class'] = tag
        return out.reset_index(drop=True)

    pools = {"coding": expressed_pool(cosmic_coding_vcf, "coding"),
             "noncoding": expressed_pool(cosmic_noncoding_vcf, "noncoding")}
    for k, v in pools.items():
        if len(v):
            q = np.percentile(v['depth'], [50, 90])
            print("[phylo] expressed somatic candidate sites (>=%d read): %d (site depth median=%d q90=%d)"
                  % (min_site_reads, len(v), q[0], q[1]))
    # Persist the SAMPLING FRAME so the absence of coverage conditioning is testable after
    # the fact: the chosen sites' depth distribution must be indistinguishable from this
    # (two-sample KS), which is exactly what the depth-uniform model would fail.
    pd.concat([v[['pos', 'depth', 'class']] for v in pools.values() if len(v)],
              ignore_index=True).to_csv(
        "%s/somatic_sampling_frame_depths.tsv" % outdirectory, sep='\t', index=False)

    # ---- 5. screen a large uniformly-drawn candidate pool -----------------------------
    # Candidates are drawn uniformly at random from the expressed frame (no coverage
    # weighting). ONE intersect then gives, for every candidate AND every clone, how many
    # allele-0 reads that clone's clade contributes -- so any candidate can fill any branch's
    # quota and the branch-length law below is preserved exactly.
    per_class = max(1, candidate_pool // 2)
    cand = []
    for cls in ("coding", "noncoding"):
        pl = pools[cls]
        if len(pl) == 0:
            continue
        take = min(per_class, len(pl))
        cand.append(pl.iloc[rng.choice(len(pl), size=take, replace=False)])
    cand = pd.concat(cand, ignore_index=True).drop_duplicates(subset=["pos"]).reset_index(drop=True)
    cand["cand_id"] = cand.index
    print("[phylo] screening %d uniformly drawn candidate sites" % len(cand))

    cbed = "%s/_phy_cand.bed" % outdirectory
    cand[["chrom", "start", "pos", "cand_id"]].sort_values(["chrom", "start"]).to_csv(
        cbed, sep="\t", header=False, index=False)
    isec = "%s/_phy_reads.txt" % outdirectory
    subprocess.run("set -o pipefail; %s intersect -a %s -b %s -split -sorted -wa -wb "
                   "| awk -F'\\t' 'BEGIN{OFS=\"\\t\"}{print $4,$3,$8,$6,$10,$15,$16}' > %s"
                   % (bedtools_path, cbed, bed12_a0, isec),
                   shell=True, executable="/bin/bash", check=True)
    if not keep_tmp:
        for f in (cbed, bed12_a0):
            try:
                os.remove(f)
            except OSError:
                pass

    counts = np.zeros((len(cand), len(nodes)), dtype=np.int32)
    n_scanned = 0
    for chunk in pd.read_csv(isec, sep="\t", header=None,
                             names=["cand_id", "pos", "read", "b_start", "strand", "bsz", "bst"],
                             dtype={"cand_id": np.int64, "read": str}, chunksize=4000000,
                             keep_default_na=False, na_filter=False):
        n_scanned += len(chunk)
        ci = chunk["read"].str.slice(0, 16).map(cell_index).to_numpy()
        ok = ~pd.isna(ci)
        if not ok.any():
            continue
        np.add.at(counts, chunk["cand_id"].to_numpy()[ok], in_subtree[ci[ok].astype(np.int64)])
    print("[phylo] scanned %d intersect rows; built a %d x %d candidate-by-clone carrier matrix"
          % (n_scanned, counts.shape[0], counts.shape[1]))

    # ---- 6. allocate ∝ branch length, then fill each quota from eligible candidates -----
    # With a per-cluster forest the weight is (branch length normalised WITHIN its tree)
    # x (that cluster's share of all cells), so mutations split across clusters in
    # proportion to cluster size while staying ∝ branch length inside each cluster.
    w = np.array([blen[c] for c in nodes], dtype=float)
    if tree.get('per_celltype'):
        ng = tree['node_group']
        grp = np.array([ng[c] for c in nodes])
        cells_in_grp = {g: float(sum(len(tree['own_cells'][c]) for c in nodes if ng[c] == g))
                        for g in set(grp)}
        tot_cells = float(sum(cells_in_grp.values()))
        for g in set(grp):
            m = (grp == g)
            if w[m].sum() > 0:
                w[m] = w[m] / w[m].sum() * (cells_in_grp[g] / tot_cells)
    cls_of = cand["class"].to_numpy()
    used = np.zeros(len(cand), dtype=bool)
    chosen_rows, shortfall = [], []
    for cls, n_cls in (("coding", n_coding), ("noncoding", n_noncoding)):
        if (cls_of == cls).sum() == 0:
            continue
        quota = rng.multinomial(n_cls, w / w.sum())
        order = rng.permutation(len(nodes))          # fill in random branch order
        deficit = 0
        for bi in order:
            b, q = nodes[bi], int(quota[bi])
            if q == 0:
                continue
            elig = np.flatnonzero((cls_of == cls) & (~used) & (counts[:, bi] >= require_alt_reads))
            take = min(q, len(elig))
            if take < q:
                deficit += q - take
                shortfall.append({"class": cls, "clone_id": b, "quota": q, "filled": take,
                                  "eligible": int(len(elig))})
            if take:
                pick = rng.choice(elig, size=take, replace=False)
                used[pick] = True
                for ix in pick:
                    chosen_rows.append((int(ix), bi))
        # redistribute any shortfall to branches that still have eligible candidates
        while deficit > 0:
            elig = np.flatnonzero((cls_of == cls) & (~used) &
                                  (counts.max(axis=1) >= require_alt_reads))
            if not len(elig):
                break
            ix = int(rng.choice(elig))
            bi = int(rng.choice(np.flatnonzero(counts[ix] >= require_alt_reads)))
            used[ix] = True
            chosen_rows.append((ix, bi))
            deficit -= 1
    mut = cand.iloc[[r[0] for r in chosen_rows]].copy().reset_index(drop=True)
    mut["clone_id"] = [nodes[r[1]] for r in chosen_rows]
    mut["n_alt_reads"] = [int(counts[r[0], r[1]]) for r in chosen_rows]
    mut["clone_depth"] = mut["clone_id"].map(tree["depth"])
    # the cell cluster the carrier clone sits in (per-cell-cluster forest); with a single
    # global tree every clone spans all clusters, so there is no one cluster to name.
    if tree.get("per_celltype"):
        mut["celltype"] = mut["clone_id"].map(tree["node_group"])
    else:
        mut["celltype"] = "NA"
    mut["n_cells_subtree"] = mut["clone_id"].map(lambda c: len(subtree[c]))
    acc = len(mut) / float(len(cand))
    print("[phylo] accepted %d/%d; screen = >=%d alt read(s) from the "
          "mutation's own clade; acceptance rate %.1f%% of screened candidates"
          % (len(mut), len(cand), require_alt_reads, 100 * acc))
    if shortfall:
        print("[phylo] WARNING: %d branch quota(s) could not be filled from eligible "
              "candidates and were redistributed: %s"
              % (len(shortfall), [{key: val for key, val in s.items() if key != "class"}
                                  for s in shortfall[:4]]))
    print("[phylo] mutations by clone depth: %s"
          % dict(sorted(mut["clone_depth"].value_counts().items())))

    # Screening report -- makes the ascertainment this screen introduces measurable.
    scr = cand.assign(accepted=used.astype(int),
                      max_clade_reads=counts.max(axis=1))[
        ["pos", "class", "depth", "accepted", "max_clade_reads"]]
    scr.to_csv("%s/somatic_screening_report.tsv" % outdirectory, sep="\t", index=False)

    # ---- 7. emit the per-read somatic rows for the accepted set -----------------------
    sel = {int(r[0]): nodes[r[1]] for r in chosen_rows}
    ref_of = dict(zip(mut["cand_id"], mut["ref"])); alt_of = dict(zip(mut["cand_id"], mut["alt"]))
    rows, carrier_cells, carrier_feats = [], defaultdict(set), defaultdict(list)
    for chunk in pd.read_csv(isec, sep="\t", header=None,
                             names=["cand_id", "pos", "read", "b_start", "strand", "bsz", "bst"],
                             dtype=str, chunksize=2000000, keep_default_na=False, na_filter=False):
        for cid_s, pos_s, rn, bstart, strand, bsz, bst in chunk.itertuples(index=False):
            cid = int(cid_s)
            cl = sel.get(cid)
            if cl is None:
                continue
            ci = cell_index.get(rn[:16])
            if ci is None or not in_subtree[ci, clone_g[cl]]:
                continue
            blocks = scIsoSim._parse_bed12_blocks(int(bstart), bsz, bst)
            epos = scIsoSim._genomic_pos_to_read_pos(int(pos_s), blocks, strand)
            if epos is None:
                continue
            r, a = ref_of[cid], alt_of[cid]
            if strand != "+":
                r, a = scIsoSim.get_complement(r), scIsoSim.get_complement(a)
            rows.append([rn, epos, r, a, 1, strand, chrom, int(pos_s), "somatic", "T", "0"])
            carrier_cells[cid].add(rn[:16])
            carrier_feats[cid].append(rn.split(":")[2].split("#")[0])
    if not keep_tmp:
        try:
            os.remove(isec)
        except OSError:
            pass

    # ---- 8. ground truth --------------------------------------------------------------
    mut["n_alt_reads_emitted"] = [len(carrier_feats.get(c, [])) for c in mut["cand_id"]]
    mut["n_cells_with_alt_reads"] = [len(carrier_cells.get(c, ())) for c in mut["cand_id"]]
    mut["feature"] = [max(set(carrier_feats[c]), key=carrier_feats[c].count)
                      if carrier_feats.get(c) else "NA" for c in mut["cand_id"]]
    mut["vaf_r"] = mut["feature"].map(lambda f: feature_ratio.get(f, float("nan")))
    mut["mutation_id"] = ["%s:%d:%s>%s" % (chrom, p, r, a)
                          for p, r, a in zip(mut["pos"], mut["ref"], mut["alt"])]
    mut["allele"] = 0
    mut["pseudobulk_depth"] = mut["depth"]
    mut["n_cells_realized"] = mut["n_cells_with_alt_reads"]
    mut["frac_cells_of_all"] = mut["n_cells_subtree"] / float(n_total_cells)
    mut["cell_barcodes"] = [";".join(sorted(carrier_cells.get(c, ()))) for c in mut["cand_id"]]
    cols = ["chrom", "pos", "ref", "alt", "class", "mutation_id", "feature", "allele",
            "celltype", "vaf_r",
            "clone_id", "clone_depth", "n_cells_subtree", "frac_cells_of_all",
            "n_cells_with_alt_reads", "n_alt_reads", "n_alt_reads_emitted", "pseudobulk_depth",
            "n_cells_realized", "cell_barcodes"]
    mut[cols].to_csv("%s/somatic_mutations_ground_truth.tsv" % outdirectory, sep="\t", index=False)

    long = []
    for _, r0 in mut.iterrows():
        obs = carrier_cells.get(r0["cand_id"], set())
        for cb in sorted(subtree[r0["clone_id"]]):
            long.append((r0["mutation_id"], cb, r0["clone_id"], r0["clone_depth"],
                         r0["celltype"], 1 if cb in obs else 0))
    pd.DataFrame(long, columns=["mutation_id", "barcode", "clone_id", "clone_depth",
                                "celltype", "has_alt_reads"]).to_csv(
        "%s/somatic_clone_carrier_cells.tsv" % outdirectory, sep="\t", index=False)
    with open("%s/somatic_mutations.vcf" % outdirectory, "w") as vf:
        vf.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for _, g in mut.iterrows():
            vf.write("%s\t%d\t.\t%s\t%s\t.\tPASS\tCLASS=%s;FEATURE=%s;CLONE=%s;CLONEDEPTH=%d;"
                     "VAF=%.4f;NCELLS=%d;NCELLS_OBS=%d;NALT=%d\n"
                     % (chrom, g["pos"], g["ref"], g["alt"], g["class"], g["feature"],
                        g["clone_id"], g["clone_depth"],
                        0.0 if pd.isna(g["vaf_r"]) else g["vaf_r"],
                        g["n_cells_subtree"], g["n_cells_with_alt_reads"], g["n_alt_reads_emitted"]))
    nz = mut["n_alt_reads_emitted"]
    print("[phylo] %d somatic read-rows; alt reads per mutation: min %d median %d max %d"
          % (len(rows), nz.min(), int(nz.median()), nz.max()))
    print("[phylo] mutations with 0 alt reads after read-position mapping: %d (should be 0)"
          % int((nz == 0).sum()))
    print("[phylo] carrier clade size: min %d median %d max %d cells"
          % (mut["n_cells_subtree"].min(), int(mut["n_cells_subtree"].median()),
             mut["n_cells_subtree"].max()))
    # Per-cell-cluster forest: every carrier cell of a mutation must share ONE simulated
    # cell-type label -- the value written to the ground truth's `celltype` column. Checked
    # on the emitted carrier barcodes, not just on the tree, and reported rather than raised
    # so a late-stage edge case cannot throw away a multi-hour run.
    if tree.get("per_celltype"):
        _ct_lab = pd.read_csv(os.path.join(outdirectory,
                                           "synthetic_cell_barcode.txt.withSynthCluster"),
                              sep="\t", header=None, names=["barcode", "celltype"], dtype=str)
        _ct_of = dict(zip(_ct_lab["barcode"], _ct_lab["celltype"]))
        _spans = {}
        for _mid, _cb in ((r[0], r[1]) for r in long):
            _spans.setdefault(_mid, set()).add(_ct_of.get(_cb, "?"))
        _multi = {k: v for k, v in _spans.items() if len(v) != 1}
        _agree = sum(1 for _, g in mut.iterrows()
                     if _spans.get(g["mutation_id"]) == {g["celltype"]})
        print("[phylo] carrier cells per mutation sharing ONE simulated cell type: %d/%d%s"
              % (len(_spans) - len(_multi), len(_spans),
                 "" if not _multi else "  WARNING %d mixed: %s"
                 % (len(_multi), list(_multi.items())[:3])))
        print("[phylo] ground-truth `celltype` matches the carriers' simulated label: %d/%d"
              % (_agree, len(mut)))

    cols11 = ["read_name", "edit_position", "ref", "alt", "editing_level", "strand",
              "Region", "Position_genome", "category", "include", "allelic"]
    base = pd.read_csv(editpos_path)
    pd.concat([base, pd.DataFrame(rows, columns=cols11)], ignore_index=True).to_csv(
        editpos_path, index=False)
    print("[phylo] wrote somatic_mutations_ground_truth.tsv, somatic_mutations.vcf, "
          "somatic_clone_carrier_cells.tsv, somatic_screening_report.tsv, clone_tree.txt, "
          "cell_clone_assignment.txt")




#####################################################################
############################ Main function #########################
#####################################################################
# run() is the 20261110 driver's main body. The calls, their order and every argument are
# the same; the driver's module-level path variables became parameters.

def make_editing_sites_population_specific(outdirectory, assignment_file, chunksize=2000000,
                                           editing_sites_file="RNA_editing_sites_levels.txt",
                                           celltype_file="synthetic_cell_barcode.txt.withSynthCluster",
                                           editing_pos_file="read_editing_positions.csv",
                                           out_file="celltype_specific_editing_sites.txt"):
    """make_editing_sites_celltype_specific with user-chosen sites and cell populations.

    `assignment_file` lists (Region, Position, cell_population). Reads from any other cell
    population never show the edit at an assigned site; every other site stays ubiquitous.
    The masking and the ground-truth table are the same as in the random version above.
    """
    ct_df = pd.read_csv(os.path.join(outdirectory, celltype_file), sep='\t', header=None,
                        names=['barcode', 'celltype'], dtype=str)
    barcode_celltype = dict(zip(ct_df['barcode'], ct_df['celltype']))
    cells_per_celltype = ct_df['celltype'].value_counts().to_dict()
    sites_df = pd.read_csv(os.path.join(outdirectory, editing_sites_file), sep='\t')
    sites_df = sites_df.rename(columns={sites_df.columns[-1]: 'editing_level'})
    sites_df['Position'] = sites_df['Position'].astype(int)
    asg = pd.read_csv(assignment_file, sep='\t', dtype={'cell_population': str})
    asg['Position'] = asg['Position'].astype(int)
    known = set(zip(sites_df['Region'].astype(str), sites_df['Position']))
    chosen = (asg[[(r, p) in known for r, p in zip(asg['Region'].astype(str), asg['Position'])]]
              [['Region', 'Position', 'cell_population']].drop_duplicates(['Region', 'Position'])
              .rename(columns={'cell_population': 'celltype'}).reset_index(drop=True))
    dropped = len(asg) - len(chosen)
    absent = sorted(set(chosen['celltype']) - set(cells_per_celltype))
    if absent:
        print("[cts-editing] WARNING: no simulated cell in population(s) %s; their sites are never edited"
              % ", ".join(absent))
    cts_map = {"%s:%d" % (r, p): c
               for r, p, c in zip(chosen['Region'].astype(str), chosen['Position'], chosen['celltype'])}
    print("[cts-editing] %d RNA editing site(s) made specific to the cell population given in the "
          "editing file%s" % (len(chosen), "" if not dropped else
                               " (%d listed site(s) are not simulated)" % dropped))
    stats = defaultdict(lambda: [0, 0, 0, 0])
    unknown_barcodes = set()
    n_rows_silenced = 0
    editpos_path = os.path.join(outdirectory, editing_pos_file)
    tmp_path = editpos_path + ".cts.tmp"
    with open(tmp_path, 'w') as out:
        header_written = False
        for chunk in pd.read_csv(editpos_path, chunksize=chunksize, dtype=str,
                                 keep_default_na=False, na_filter=False):
            key = chunk['Region'] + ':' + chunk['Position_genome']
            site_ct = key.map(cts_map)
            hit = ((chunk['category'] == 'RNA_editing') & site_ct.notna()).to_numpy()
            if hit.any():
                hit_idx = chunk.index[hit]
                site_ct_h = site_ct[hit_idx]
                read_ct = chunk.loc[hit_idx, 'read_name'].str.slice(0, 16).map(barcode_celltype)
                unknown_barcodes.update(chunk.loc[hit_idx, 'read_name'][read_ct.isna()].str.slice(0, 16))
                in_ct = site_ct_h.eq(read_ct).to_numpy()
                covering = (chunk.loc[hit_idx, 'include'] == 'T').to_numpy()
                edited = (chunk.loc[hit_idx, 'editing_level'] == '1').to_numpy()
                agg = pd.DataFrame({'key': key[hit_idx].to_numpy(),
                                    'covering': covering.astype(int),
                                    'in_celltype': (covering & in_ct).astype(int),
                                    'edited_before': edited.astype(int),
                                    'edited_after': (edited & in_ct).astype(int)}).groupby('key').sum()
                for k, row in agg.iterrows():
                    s = stats[k]
                    s[0] += int(row['covering']);      s[1] += int(row['in_celltype'])
                    s[2] += int(row['edited_before']); s[3] += int(row['edited_after'])
                off = ~in_ct
                chunk.loc[hit_idx[off], 'editing_level'] = '0'
                n_rows_silenced += int((edited & off).sum())
            chunk.to_csv(out, index=False, header=not header_written)
            header_written = True
    if unknown_barcodes:
        os.remove(tmp_path)
        raise RuntimeError("[cts-editing] %d read barcodes absent from %s (e.g. %s)"
                           % (len(unknown_barcodes), celltype_file, sorted(unknown_barcodes)[:3]))
    os.replace(tmp_path, editpos_path)
    print("[cts-editing] silenced %d edited read-site rows (reads outside the site's cell population)"
          % n_rows_silenced)
    meta = sites_df.groupby(['Region', 'Position']).agg(
        Ref=('Ref', 'first'), Ed=('Ed', 'first'),
        Strand=('Strand', lambda x: ','.join(sorted(set(x)))),
        input_editing_level=('editing_level', 'max'),
        n_site_entries=('Position', 'size')).reset_index()
    gt = chosen.merge(meta, on=['Region', 'Position'], how='left')
    keys = gt['Region'].astype(str) + ':' + gt['Position'].astype(str)
    gt['n_cells_in_celltype'] = gt['celltype'].map(cells_per_celltype).fillna(0).astype(int)
    gt['n_reads_covering'] = [stats[k][0] for k in keys]
    gt['n_reads_in_celltype'] = [stats[k][1] for k in keys]
    gt['n_reads_edited_before'] = [stats[k][2] for k in keys]
    gt['n_reads_edited_after'] = [stats[k][3] for k in keys]
    gt = gt[['Region', 'Position', 'Ref', 'Ed', 'Strand', 'input_editing_level', 'n_site_entries',
             'celltype', 'n_cells_in_celltype', 'n_reads_covering', 'n_reads_in_celltype',
             'n_reads_edited_before', 'n_reads_edited_after']]
    gt.to_csv(os.path.join(outdirectory, out_file), sep='\t', index=False)


def errors_from_profile(profile, outdirectory, synthetic_fastq_prename):
    """scIsoSim.scRNA_ErrorBase with a user-supplied error profile: the same substitution and
    FASTQ-sorting steps, but the profile is read from `profile` instead of being measured in
    the input BAM with fgbio ErrorRateByReadPosition."""
    import shutil
    import subprocess
    real_error_rate_file = outdirectory + "/" + "Real.error_rate_by_read_position.txt"
    shutil.copyfile(profile, real_error_rate_file)
    print("[scVarSim] sequencing errors from the supplied profile: %s" % profile)
    scIsoSim.SubstiError(real_error_rate_file, outdirectory, synthetic_fastq_prename)
    sort_fastq_read1_cmd = "cat %s/%s.read1.bed2fa.fq | paste - - - - | sort -k1,1 -S 3G | tr '\t' '\n' > %s/%s.ErrorIncluded.read1.bed2fa.sorted.fq" % (outdirectory, synthetic_fastq_prename, outdirectory, synthetic_fastq_prename)
    sort_fastq_read2_cmd = "cat %s/%s.ErrorIncluded.read2.bed2fa.fq | paste - - - - | sort -k1,1 -S 3G | tr '\t' '\n' > %s/%s.ErrorIncluded.read2.bed2fa.sorted.fq" % (outdirectory, synthetic_fastq_prename, outdirectory, synthetic_fastq_prename)
    for cmd in (sort_fastq_read1_cmd, sort_fastq_read2_cmd):
        res = subprocess.run(cmd, shell=True, executable="/bin/bash", stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if res.returncode != 0:
            raise RuntimeError("sorting FASTQ failed: %s\n%s" % (cmd, res.stderr.decode()))


ERROR_PROFILE_COLUMNS = ["position", "error_rate",
                         "a_to_c_error_rate", "a_to_g_error_rate", "a_to_t_error_rate",
                         "c_to_a_error_rate", "c_to_g_error_rate", "c_to_t_error_rate",
                         "g_to_a_error_rate", "g_to_c_error_rate", "g_to_t_error_rate",
                         "t_to_a_error_rate", "t_to_c_error_rate", "t_to_g_error_rate"]


def check_error_profile(path, read_len, out_path):
    """Validate a user error profile (fgbio ErrorRateByReadPosition format) and write it,
    sorted by read position, to out_path. Returns the number of positions."""
    prof = pd.read_csv(path, sep="\t")
    missing = [c for c in ERROR_PROFILE_COLUMNS if c not in prof.columns]
    if missing:
        raise ValueError("error profile %s lacks the column(s) %s; it must be the table written "
                         "by fgbio ErrorRateByReadPosition" % (path, ", ".join(missing)))
    if "read_number" in prof.columns and prof["read_number"].nunique() > 1:
        raise ValueError("error profile %s has rows for several reads (read_number %s); keep the "
                         "rows of the cDNA read only, e.g. awk -F'\\t' 'NR==1 || $1==2' %s"
                         % (path, sorted(prof["read_number"].unique().tolist()), path))
    prof = prof.sort_values("position").reset_index(drop=True)
    rates = prof[ERROR_PROFILE_COLUMNS[1:]]
    if rates.isna().any().any() or (rates < 0).any().any() or (rates > 1).any().any():
        raise ValueError("error profile %s: rates must be numbers between 0 and 1" % path)
    if len(prof) < read_len:
        print("[scvarsim] note: the error profile covers %d read positions; positions %d-%d get "
              "no sequencing errors" % (len(prof), len(prof) + 1, read_len))
    prof.to_csv(out_path, sep="\t", index=False)
    return len(prof)


def run(bam, barcodes, reference, annotation, genome_sizes, chrom,
        snp_vcf, indel_vcf, editing_table,
        somatic_vcf, allelic_ratio_rds,
        outdir, tools, sample_name="sample", replicate=1, read_len=READ_LEN_20261110,
        n_cores=8, cts_fraction=0.0, somatic=True, error_profile=None,
        cell_labels=None, editing_populations=None,
        somatic_mutations=N_SOMATIC_CODING + N_SOMATIC_NONCODING,
        somatic_min_alt_reads=PHYLO_REQUIRE_ALT_READS, clone_beta=PHYLO_BETA,
        clone_alpha=PHYLO_DIRICHLET_ALPHA, clone_leaves_min=PHYLO_LEAVES_MIN,
        clone_leaves_max=PHYLO_LEAVES_MAX, clone_leaves_scale=PHYLO_LEAVES_SCALE):
    """Simulate one chromosome (one replicate) into `outdir`.

    tools: dict with samtools_dir, bedtools_dir, seqtk_dir, fgbio_jar, picard_jar.
    error_profile: optional fgbio ErrorRateByReadPosition table to use instead of the profile
    measured in the input BAM (None = measure it, as for the 20261110 data).
    cell_labels: optional file with one cell-population label per input cell (barcode order);
    replaces the Louvain clustering (None = cluster, as for the 20261110 data).
    editing_populations: optional table (Region, Position, Strand, cell_population) of RNA
    editing sites to make specific to one cell population; replaces the random choice of
    cts_fraction.
    somatic_vcf / somatic_mutations: the somatic candidate sites form ONE pool from which up to
    somatic_mutations sites are drawn (default 400 = the 200 coding + 200 noncoding of the
    20261110 data, which drew from two pools). The pool is passed in the driver's noncoding
    slot with an empty coding pool, and the screened candidate pool is doubled so the same
    total number of candidates (40,000) is screened as with two pools.
    somatic_min_alt_reads / clone_*: parameters of the somatic clonal model; the defaults are
    the values used for the 20261110 data.
    """
    # ---- the driver's "User Input" block, now parameters ----------------------------------
    chr = chrom
    rep = int(replicate)
    REP_SEED_OFFSET = 1000 * (rep - 1)
    CTS_SEED = 2026 + REP_SEED_OFFSET
    SOMATIC_SEED = 2026 + REP_SEED_OFFSET
    ASE_SEED = 2023 + REP_SEED_OFFSET
    CTS_FRACTION = float(cts_fraction)
    N_SOMATIC_CODING = 0                              # one pool (see the docstring)
    N_SOMATIC_NONCODING = int(somatic_mutations)
    candidate_pool = 2 * PHYLO_CANDIDATE_POOL         # per_class = candidate_pool // 2
    PHYLO_REQUIRE_ALT_READS = int(somatic_min_alt_reads)
    PHYLO_BETA = float(clone_beta)
    PHYLO_DIRICHLET_ALPHA = float(clone_alpha)
    PHYLO_LEAVES_MIN = int(clone_leaves_min)
    PHYLO_LEAVES_MAX = int(clone_leaves_max)
    PHYLO_LEAVES_SCALE = clone_leaves_scale
    NCORES = int(n_cores)
    filename = sample_name
    samtools_directory = tools["samtools_dir"]
    bedtools_directory = tools["bedtools_dir"]
    seqtk_directory = tools["seqtk_dir"]
    fgbio_jarfile = tools["fgbio_jar"]
    picard_jarfile = tools["picard_jar"]
    INPUT_cells_barcode_file = os.path.abspath(barcodes)
    INPUT_bamfile = os.path.abspath(bam)
    INPUT_genome_size_file = os.path.abspath(genome_sizes)
    INPUT_genome_annotation = os.path.abspath(annotation)
    referenceGenome_file = os.path.abspath(reference)
    INPUT_RED_site = os.path.abspath(editing_table)
    outdirectory = os.path.abspath(outdir)
    INPUT_SNP_site = os.path.abspath(snp_vcf)
    INPUT_INDEL_site = os.path.abspath(indel_vcf)
    ALLELIC_RATIO_RDS = os.path.abspath(allelic_ratio_rds)
    COSMIC_CODING_VCF = os.path.join(os.path.abspath(outdir), "_empty_coding_pool.vcf")
    COSMIC_NONCODING_VCF = os.path.abspath(somatic_vcf)

    print("[scVarSim] chromosome=%s replicate=%d  somatic model=%s  seeds: CTS=%d SOMATIC=%d ASE=%d"
          % (chr, rep, SOMATIC_MODEL if SOMATIC_CLONAL else "unstructured",
             CTS_SEED, SOMATIC_SEED, ASE_SEED))
    print("[scVarSim] output directory: %s" % outdirectory)

    Embed_seq_error = True
    somatic_mutation = bool(somatic)                 # driver: True
    celltype_specific_editing = CTS_FRACTION > 0     # driver: True (with CTS_FRACTION = 0.10)
    if not os.path.isdir(outdirectory):
        os.makedirs(outdirectory)
    else:
        for _stale in glob.glob(outdirectory + "/*.read.bed") + glob.glob(outdirectory + "/*.read.bed12"):
            os.remove(_stale)
    with open(COSMIC_CODING_VCF, "w") as _fh:              # one somatic pool: empty coding slot
        _fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    _cwd = os.getcwd()
    os.chdir(outdirectory)
    try:
        ######################## Generate Feature Set ########################
        gene_bedfile = outdirectory + "/" + "scReadSim.Gene.bed"
        intergene_bedfile = outdirectory + "/" + "scReadSim.InterGene.bed"
        Utility.scRNA_CreateFeatureSets(INPUT_bamfile, samtools_directory, bedtools_directory, outdirectory, INPUT_genome_annotation, INPUT_genome_size_file)

        ######################## Generate UMI Count matrix ########################
        UMI_gene_count_mat_filename = "%s.gene.countmatrix" % filename
        UMI_intergene_count_mat_filename = "%s.intergene.countmatrix" % filename
        Utility.scRNA_bam2countmat_paral(cells_barcode_file=INPUT_cells_barcode_file, bed_file=gene_bedfile, INPUT_bamfile=INPUT_bamfile, outdirectory=outdirectory, count_mat_filename=UMI_gene_count_mat_filename, UMI_modeling=True, UMI_tag = "UB:Z", n_cores=NCORES)
        Utility.scRNA_bam2countmat_paral(cells_barcode_file=INPUT_cells_barcode_file, bed_file=intergene_bedfile, INPUT_bamfile=INPUT_bamfile, outdirectory=outdirectory, count_mat_filename=UMI_intergene_count_mat_filename, UMI_modeling=True, UMI_tag = "UB:Z", n_cores=NCORES)

        ######################## Prepare for RNA editing sites and PHASED SNPs/indels ########################
        scIsoSim.prepare_SNP_RED_list_phased(INPUT_SNP_site,INPUT_INDEL_site,INPUT_RED_site, outdirectory,min_edit = 0.01,max_edit=0.99)

        ######################## Synthetic Matrix Training ########################
        if cell_labels is None:
            GenerateSyntheticCount.scRNA_GenerateSyntheticCount(count_mat_filename=UMI_gene_count_mat_filename, directory=outdirectory, outdirectory=outdirectory ,n_cores = NCORES)
            celllabel_file = outdirectory + "/" + UMI_gene_count_mat_filename + ".LouvainClusterResults.txt"
        else:
            # user-supplied cell populations instead of Louvain clustering
            celllabel_file = os.path.abspath(cell_labels)
            GenerateSyntheticCount.scRNA_GenerateSyntheticCount(count_mat_filename=UMI_gene_count_mat_filename, directory=outdirectory, outdirectory=outdirectory, celllabel_file=celllabel_file, n_cores = NCORES)
        GenerateSyntheticCount.scRNA_GenerateSyntheticCount(count_mat_filename=UMI_intergene_count_mat_filename, directory=outdirectory, outdirectory=outdirectory, celllabel_file=celllabel_file, n_cores = NCORES)

        synthetic_countmat_gene_file = UMI_gene_count_mat_filename + ".scDesign2Simulated.txt"
        synthetic_countmat_intergene_file = UMI_intergene_count_mat_filename + ".scDesign2Simulated.txt"
        OUTPUT_cells_barcode_file = "synthetic_cell_barcode.txt"
        gene_read_bedfile_prename = "%s.syntheticBAM.gene" % filename
        intergene_read_bedfile_prename = "%s.syntheticBAM.intergene" % filename
        BED_filename_combined_pre = "%s.syntheticBAM.combined" % filename
        synthetic_cell_label_file = UMI_gene_count_mat_filename + ".scDesign2Simulated.CellTypeLabel.txt"

        scIsoSim.scRNA_GenerateBAMCoord_spliced(
                bed_file=gene_bedfile, UMI_count_mat_file=outdirectory + "/" + synthetic_countmat_gene_file, synthetic_cell_label_file=outdirectory + "/" + synthetic_cell_label_file, read_bedfile_prename=gene_read_bedfile_prename, INPUT_bamfile=INPUT_bamfile, outdirectory=outdirectory, OUTPUT_cells_barcode_file=OUTPUT_cells_barcode_file, jitter_size=5, read_len=read_len)
        scIsoSim.scRNA_GenerateBAMCoord_spliced(
                bed_file=intergene_bedfile, UMI_count_mat_file=outdirectory + "/" + synthetic_countmat_intergene_file, synthetic_cell_label_file=outdirectory + "/" + synthetic_cell_label_file, read_bedfile_prename=intergene_read_bedfile_prename, INPUT_bamfile=INPUT_bamfile, outdirectory=outdirectory, OUTPUT_cells_barcode_file=OUTPUT_cells_barcode_file, jitter_size=5, read_len=read_len)
        scRNA_GenerateBAM.scRNA_CombineBED(outdirectory=outdirectory, gene_read_bedfile_prename=gene_read_bedfile_prename, intergene_read_bedfile_prename=intergene_read_bedfile_prename, BED_filename_combined_pre=BED_filename_combined_pre)
        scIsoSim.combine_bed12(outdirectory=outdirectory, gene_read_bedfile_prename=gene_read_bedfile_prename, intergene_read_bedfile_prename=intergene_read_bedfile_prename, BED_filename_combined_pre=BED_filename_combined_pre)
        synthetic_fastq_prename = BED_filename_combined_pre

        # haplotype per (cell, UMI, feature) molecule
        assign_read_alleles_ASE_molecule(outdirectory, BED_filename_combined_pre, ALLELIC_RATIO_RDS,
                                         per_cell=False, seed=ASE_SEED)
        scIsoSim.prepare_editing_parallel_spliced_ASE(outdirectory,BED_filename_combined_pre,RNA_editing_list = outdirectory + "/" + 'RNA_editing_sites_levels.txt',SNPs = outdirectory + "/" + 'SNPs.txt', n_jobs = NCORES,mode = "10x")

        if editing_populations is not None:
            make_editing_sites_population_specific(outdirectory, editing_populations)
        elif celltype_specific_editing == True:
            make_editing_sites_celltype_specific(outdirectory, fraction=CTS_FRACTION, seed=CTS_SEED,
                                                 weight_by_celltype_size=CTS_WEIGHT_BY_CELLTYPE_SIZE)

        if somatic_mutation == True:
            if SOMATIC_CLONAL == True and SOMATIC_MODEL == "phylo":
                try:
                    introduce_somatic_mutations_phylo(
                        outdirectory, BED_filename_combined_pre, referenceGenome_file,
                        COSMIC_CODING_VCF, COSMIC_NONCODING_VCF, chr,
                        n_coding=N_SOMATIC_CODING, n_noncoding=N_SOMATIC_NONCODING,
                        min_site_reads=PHYLO_MIN_SITE_READS, require_alt_reads=PHYLO_REQUIRE_ALT_READS,
                        candidate_pool=candidate_pool, n_leaves=PHYLO_N_LEAVES,
                        per_celltype=PHYLO_PER_CELLTYPE, leaves_scale=PHYLO_LEAVES_SCALE,
                        leaves_min=PHYLO_LEAVES_MIN, leaves_max=PHYLO_LEAVES_MAX,
                        beta=PHYLO_BETA, dirichlet_alpha=PHYLO_DIRICHLET_ALPHA,
                        branch_mean=PHYLO_BRANCH_MEAN, seed=SOMATIC_SEED)
                except (ValueError, TypeError) as err:
                    # The function stops early when none of the candidate sites is covered by
                    # a simulated read (or none passes its screen). It writes reads only as its
                    # very last step, so the simulation continues without somatic mutations.
                    gt = os.path.join(outdirectory, "somatic_mutations_ground_truth.tsv")
                    placed = 0
                    if os.path.exists(gt):
                        placed = max(0, sum(1 for _ in open(gt)) - 1)
                    if placed:
                        raise
                    print("[scVarSim] WARNING: no somatic mutation could be placed (%s). "
                          "None of the somatic candidate sites is covered by a simulated read. "
                          "Continuing without somatic mutations." % err)
            elif SOMATIC_CLONAL == True:
                introduce_somatic_mutations_clonal(
                    outdirectory, BED_filename_combined_pre, referenceGenome_file,
                    COSMIC_CODING_VCF, COSMIC_NONCODING_VCF, chr,
                    n_coding=N_SOMATIC_CODING, n_noncoding=N_SOMATIC_NONCODING,
                    min_alt_reads=SOMATIC_MIN_ALT_READS, min_pseudobulk_reads=SOMATIC_MIN_PSEUDOBULK,
                    layers_min=CLONE_LAYERS_MIN, layers_max=CLONE_LAYERS_MAX, branching=CLONE_BRANCHING,
                    min_cells_per_clone=CLONE_MIN_CELLS, dirichlet_alpha=CLONE_DIRICHLET_ALPHA,
                    layers_mode=CLONE_LAYERS_MODE,
                    depth_safety=SOMATIC_DEPTH_SAFETY, seed=SOMATIC_SEED)
            else:
                scIsoSim.introduce_somatic_mutations_cosmic(outdirectory, BED_filename_combined_pre, referenceGenome_file, COSMIC_CODING_VCF, COSMIC_NONCODING_VCF, chr, n_coding=N_SOMATIC_CODING, n_noncoding=N_SOMATIC_NONCODING, max_cells=200, min_pseudobulk_reads=SOMATIC_MIN_PSEUDOBULK)

        ######################## Generate FASTQ ########################
        scIsoSim.scRNA_BED2FASTQ_spliced(bedtools_directory=bedtools_directory, seqtk_directory=seqtk_directory, referenceGenome_file=referenceGenome_file, outdirectory=outdirectory, BED_filename_combined=BED_filename_combined_pre, synthetic_fastq_prename=synthetic_fastq_prename)
        scIsoSim.process_indels_in_reads_spliced(outdirectory,synthetic_fastq_prename,referenceGenome_file,n_jobs=NCORES)

        if Embed_seq_error == True:
            # Sequence dictionary for fgbio/htsjdk (genome.dict next to genome.fa).
            genome_dict_file = os.path.splitext(referenceGenome_file)[0] + ".dict"
            if not os.path.exists(genome_dict_file):
                tmp_dict_file = "%s.tmp.%d.dict" % (os.path.splitext(referenceGenome_file)[0], os.getpid())
                command_error = f"""
                java -jar {picard_jarfile} CreateSequenceDictionary \
                        -R {referenceGenome_file} \
                        -O {tmp_dict_file}
                """
                ret = os.system(command_error)
                if ret != 0:
                    raise RuntimeError("Picard CreateSequenceDictionary failed (exit %d): %s" % (ret, command_error))
                if not os.path.exists(genome_dict_file):
                    os.replace(tmp_dict_file, genome_dict_file)
                else:
                    os.remove(tmp_dict_file)
            # Sequencing errors: per-position substitution rates estimated from the input BAM
            # (fgbio ErrorRateByReadPosition), then applied to the synthetic reads.
            if error_profile is None:
                scIsoSim.scRNA_ErrorBase(fgbio_jarfile=fgbio_jarfile, INPUT_bamfile=INPUT_bamfile, referenceGenome_file=referenceGenome_file, outdirectory=outdirectory, synthetic_fastq_prename=BED_filename_combined_pre)
            else:
                errors_from_profile(error_profile, outdirectory, BED_filename_combined_pre)
            # Apply germline SNPs, RNA edits and somatic SNVs (all in read_editing_positions.csv).
            scIsoSim.mutate_fastq_sequences_parallel(read_editing_pos = outdirectory + "/" + "read_editing_positions.csv", input_read1 = outdirectory + "/" + BED_filename_combined_pre + ".ErrorIncluded.read1.bed2fa.sorted.fq", input_read2 = outdirectory + "/" + BED_filename_combined_pre + ".ErrorIncluded.read2.bed2fa.sorted.fq", output_read1 = outdirectory + "/" + BED_filename_combined_pre + ".EditingIncluded_ErrorIncluded.read1.bed2fa.sorted.fq", output_read2 = outdirectory + "/" + BED_filename_combined_pre + ".EditingIncluded_ErrorIncluded.read2.bed2fa.sorted.fq", synthetic_editing = outdirectory + "/" +'Synthetic_RNA_editing_events.csv',outdirectory = outdirectory, ErrorInclude = Embed_seq_error)
            ensure_indel_log_header(outdirectory + "/" + BED_filename_combined_pre + ".introduced_indel.csv")
            scIsoSim.output_vcf_from_csvs(snv_csv = outdirectory + "/ErrorIncluded_Synthetic_RNA_editing_events.csv", indel_csv = outdirectory + "/" + BED_filename_combined_pre + ".introduced_indel.csv", out_vcf = outdirectory + "/variants.vcf")
    finally:
        os.chdir(_cwd)
    return outdirectory
