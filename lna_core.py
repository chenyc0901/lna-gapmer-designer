import pandas as pd
from Bio.Seq import Seq
from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML
import re

def parse_bsj_sequence(bsj_str):
    if "|" not in bsj_str:
        raise ValueError("BSJ sequence must contain exactly one '|' character.")
    left, right = bsj_str.split("|")
    return left.upper(), right.upper()

def get_compatible_architectures(length):
    if length == 16:
        return ["3-10-3"]
    elif length == 18:
        return ["3-12-3", "4-10-4"]
    elif length == 20:
        return ["4-12-4"]
    return []

def generate_bsj_windows(left_seq, right_seq, lengths=[16, 18, 20], min_each_side=5):
    windows = []
    for length in lengths:
        for left_len in range(min_each_side, length - min_each_side + 1):
            right_len = length - left_len
            if left_len > len(left_seq) or right_len > len(right_seq):
                continue
            
            target = left_seq[-left_len:] + right_seq[:right_len]
            windows.append({
                "target_sequence": target,
                "length": length,
                "left_nt": left_len,
                "right_nt": right_len,
                "bsj_position": left_len
            })
    return windows

def calc_gc_content(seq):
    gc = sum(1 for nt in seq if nt in "GC")
    return (gc / len(seq)) * 100

def max_homopolymer(seq):
    return max(len(m.group(0)) for m in re.finditer(r'(.)\1*', seq))

def score_bsj_balance(left_nt, right_nt):
    min_side = min(left_nt, right_nt)
    if min_side < 5:
        return 0
    if 8 <= left_nt <= 10 and 8 <= right_nt <= 10:
        return 100
    if min_side >= 7:
        return 80
    if min_side >= 5:
        return 60
    return 0

def format_gapmer_notation(seq, architecture):
    parts = list(map(int, architecture.split("-")))
    lna_left = parts[0]
    dna_gap = parts[1]
    lna_right = parts[2]
    
    notation = ""
    # Left LNA
    for nt in seq[:lna_left]:
        notation += f"+{nt}*"
    # DNA gap
    for nt in seq[lna_left : lna_left + dna_gap]:
        notation += f"{nt}*"
    # Right LNA
    for i, nt in enumerate(seq[lna_left + dna_gap:]):
        notation += f"+{nt}"
        if i < lna_right - 1:
            notation += "*"
    return notation

def run_online_blastn_batch(sequences):
    """
    Runs an online blastn using Biopython for a batch of sequences.
    Returns a list of (exact_hits, near_hits) tuples.
    """
    if not sequences:
        return []
        
    fasta_str = ""
    for i, seq in enumerate(sequences):
        fasta_str += f">seq_{i}\n{seq}\n"
        
    try:
        result_handle = NCBIWWW.qblast(
            "blastn", "refseq_rna", fasta_str, 
            entrez_query="Homo sapiens[organism]", 
            word_size=7, expect=1000, hitlist_size=50
        )
        records = list(NCBIXML.parse(result_handle))
        
        results = []
        for i, blast_record in enumerate(records):
            exact_hits = 0
            near_hits = 0
            seq = sequences[i]
            for alignment in blast_record.alignments:
                for hsp in alignment.hsps:
                    match_len = hsp.identities
                    total_len = hsp.align_length
                    mismatches = total_len - match_len
                    if mismatches == 0 and match_len >= len(seq) - 2:
                        exact_hits += 1
                    elif mismatches <= 2 and match_len >= len(seq) - 2:
                        near_hits += 1
            results.append((exact_hits, near_hits))
        return results
    except Exception as e:
        print(f"BLAST Error: {e}")
        return [(0, 0) for _ in sequences]

def generate_mismatch_variants(seq, architecture):
    """ Generates multiple mismatch variants preserving length and GC """
    flip_map = {'A': 'G', 'G': 'A', 'C': 'T', 'T': 'C'}
    
    if len(seq) == 16:
        pos_sets = [[3, 6, 9, 12], [4, 7, 10, 13], [2, 5, 8, 11], [1, 4, 7, 10], [5, 8, 11, 14]]
    elif len(seq) == 18:
        pos_sets = [[4, 7, 10, 13, 16], [3, 6, 9, 12, 15], [5, 8, 11, 14, 17], [2, 6, 9, 12, 16], [1, 4, 8, 11, 15]]
    else: # 20
        pos_sets = [[4, 8, 12, 16, 18], [3, 7, 11, 15, 17], [5, 9, 13, 17, 19], [2, 6, 10, 14, 18], [6, 10, 14, 16, 19]]
        
    variants = []
    for pos_list in pos_sets:
        control_seq = list(seq)
        for pos in pos_list:
            if pos < len(control_seq):
                control_seq[pos] = flip_map[control_seq[pos]]
        c_seq_str = "".join(control_seq)
        variants.append({
            "seq": c_seq_str,
            "notation": format_gapmer_notation(c_seq_str, architecture)
        })
    return variants

def run_pipeline(bsj_str, lengths=[16, 18, 20], gc_min=35, gc_max=65, do_blast=True, progress_callback=None):
    if progress_callback: progress_callback("1. Parsing BSJ sequence and generating sliding windows...")
    left, right = parse_bsj_sequence(bsj_str)
    windows = generate_bsj_windows(left, right, lengths)
    
    candidates = []
    rejected = []
    
    # 1. Generate & Filter
    if progress_callback: progress_callback(f"2. Generating antisense sequences and filtering (GC & Homopolymers) for {len(windows)} windows...")
    for w in windows:
        target = w["target_sequence"]
        antisense = str(Seq(target).reverse_complement())
        
        gc = calc_gc_content(antisense)
        hp = max_homopolymer(antisense)
        bsj_score = score_bsj_balance(w["left_nt"], w["right_nt"])
        
        architectures = get_compatible_architectures(w["length"])
        
        for arch in architectures:
            cand = {
                "Target": target,
                "Antisense (Order)": antisense,
                "Length": w["length"],
                "Architecture": arch,
                "Notation": format_gapmer_notation(antisense, arch),
                "GC%": round(gc, 1),
                "Left_NT": w["left_nt"],
                "Right_NT": w["right_nt"],
                "BSJ_Score": bsj_score,
                "Homopolymer_Max": hp
            }
            
            # Hard filters
            if hp > 4 or gc < gc_min or gc > gc_max:
                cand["Reject_Reason"] = "GC out of range" if (gc < gc_min or gc > gc_max) else "Homopolymer > 4"
                rejected.append(cand)
            else:
                candidates.append(cand)
                
    # Rank current candidates before BLAST (to save time, we might only BLAST top ones)
    candidates.sort(key=lambda x: (x["BSJ_Score"], -abs(x["GC%"] - 50)), reverse=True)
    
    # User requested to BLAST top 10 candidates.
    top_candidates = candidates[:10]
    
    # 2. Gather sequences for batch BLASTn
    variants = []
    if top_candidates:
        best = top_candidates[0]
        variants = generate_mismatch_variants(best["Antisense (Order)"], best["Architecture"])
        
    if do_blast:
        if progress_callback: progress_callback(f"3. Running online BLASTn in a single batch for {len(top_candidates)} candidates and {len(variants)} controls... (Takes 1-2 minutes)")
        all_seqs = [c["Antisense (Order)"] for c in top_candidates] + [v["seq"] for v in variants]
        blast_results = run_online_blastn_batch(all_seqs)
        
        # Unpack results for top_candidates
        for i, c in enumerate(top_candidates):
            exact, near = blast_results[i]
            c["Exact_Offtargets"] = exact
            c["Near_Offtargets"] = near
            c["Offtarget_Penalty"] = exact * 20 + near * 5
            c["Final_Score"] = c["BSJ_Score"] - c["Offtarget_Penalty"]
            
        # Unpack results for variants
        for i, var in enumerate(variants):
            exact, near = blast_results[len(top_candidates) + i]
            var["Exact_Offtargets"] = exact
            var["Near_Offtargets"] = near
            var["Offtarget_Penalty"] = exact * 20 + near * 5
            
        variants.sort(key=lambda x: x["Offtarget_Penalty"])
    else:
        for c in top_candidates:
            c["Exact_Offtargets"] = "Skipped"
            c["Near_Offtargets"] = "Skipped"
            c["Final_Score"] = c["BSJ_Score"]
        for var in variants:
            var["Exact_Offtargets"] = "Skipped"
            var["Near_Offtargets"] = "Skipped"
            var["Offtarget_Penalty"] = "Skipped"
            
    top_candidates.sort(key=lambda x: x["Final_Score"], reverse=True)
    
    # Generate Controls output
    if progress_callback: progress_callback("4. Formatting final output tables...")
    controls = []
    if variants:
        best = top_candidates[0]
        for i, var in enumerate(variants):
            controls.append({
                "Type": f"Mismatch Control (Rank {i+1})",
                "Derived_From": best["Target"],
                "Sequence": var["seq"],
                "Architecture": best["Architecture"],
                "Notation": var["notation"],
                "Exact_Offtargets": var.get("Exact_Offtargets"),
                "Near_Offtargets": var.get("Near_Offtargets"),
                "Offtarget_Penalty": var.get("Offtarget_Penalty")
            })
            
    return pd.DataFrame(top_candidates), pd.DataFrame(rejected), pd.DataFrame(controls)
