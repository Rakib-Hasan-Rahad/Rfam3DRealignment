"""Analysis settings for a2_resolve.py (one switch per modelling choice). The values below are the settings used for the
reported results. A run with other values is started as `python scripts/a2_resolve.py key=value ...`; its outputs go to
a subfolder named after the changed switches, so the main results are never overwritten.

Fixed choices (not switches): the cut-off c of Algorithm 4 is the 95th percentile of the spatial distances of all
concordant residue-residue matchings of the analysed pairs; distances are measured in STAR3D's superposition; an RDG
without the distances it needs stays unresolved.
"""
CONFIG = {
    "concordant_partners": True,       # True: a concordant matching can be the partner of a paired RDG
    "no_coords": "rfam_kept",          # residues without coordinates: their RDGs are not resolved or counted and Rfam's
                                       # matching is kept as an anchor; "as_any_residue": processed like any residue
    "distance": "mean_atoms",          # spatial distance of a matching (manuscript Section 2.2): "mean_atoms" = mean
                                       # Euclidean distance over all corresponding heavy atoms present in both residues
                                       # (sugar-phosphate atoms; base atoms if both purines or both pyrimidines);
                                       # alternatives: "beads" (RNAJP five-bead model: P, C4', N9/N1, C2, C6/C4),
                                       # "ring_centre" (centres of C1' + rigid base-ring atoms), "c1" (C1'-C1')
    "idi_max": 2.0,                    # isosteric = same geometric family and orientation, IDI <= idi_max
    "pair_distance": "sum",            # distance of a matching pair: "sum" | "max" of its two matchings' distances
    "gap_scores": (2, -3, 5, 2),       # anchored global alignment: match, mismatch, gap open, gap extend (BLASTN)
    "fill_end_segments": False,        # False (manuscript): only the regions between consecutive anchors are aligned;
                                       # True: the regions before the first and after the last anchor are aligned too
    "keep_gap_decisions": False,       # True: a residue whose RDG was left to the gap is not realigned by gap filling
    "pair_filters": True,              # analyse only pairs passing the two pair filters (coverage and longest gap)
    "pair_set": "all",                 # "all" | "all_c1": only pairs in which every residue has a C1' atom
    "r_rule": "both_canonical",        # core set R: Rfam consensus pairs canonical in both sequences | "both_canonical_in_3D"
}
