# This file contains all reusable functions for loading and processing ACW results.

# Functions:
#   1. get_all_scans_acw(filepath; acw_type=:tau)
#      - Loads one subject's JLD2 file and returns one tau value per scan (6 scans)
#      - Uses median across ROIs per scan
#      - Returns array of (subject, task, acw) named tuples
#
#   2. get_subject_acw_from_scans(filepath; acw_type=:tau)
#      - Calls get_all_scans_acw, then averages (mean) across all 6 scans
#      - Returns a single tau value per subject
#
#   3. get_all_acw_values(filepath; acw_type=:tau)
#      - Returns all individual ROI tau values pooled across all scans (unaveraged)
#      - Used for distribution plots and quality control


using JLD2, Statistics, StatsBase, IntrinsicTimescales

# ==================== Determine which ACW calculation method to use ==================== 
function get_acw_index(acw_type::Symbol)
    if acw_type == :auc
        return 1
    elseif acw_type == :tau
        return 2
    else
        error("Unknown acw_type: $acw_type. Use :auc or :tau")
    end
end


# ===== Load one subject's file and return one tau/auc value per scan (6 scans) =====
function get_all_scans_acw(filepath; acw_type=:tau)
    data = load(filepath)
    subject = match(r"sub-\d+", basename(filepath)).match
    
    scans = data["scans"]
    task_names = ["ca1", "ca2", "conc1", "conc2", "metta1", "metta2"]
    idx = get_acw_index(acw_type)
    
    results = []
    for (scan_idx, scan_result) in enumerate(scans)
        acw_values = scan_result.acw_results[idx]
        acw_values_clean = filter(!isnan, collect(acw_values))
        
        # Use median across ROIs (robust to right-skewed distributions)
        acw = median(acw_values_clean)
        
        task = scan_idx <= length(task_names) ? task_names[scan_idx] : "scan_$scan_idx"
        push!(results, (subject=subject, task=task, acw=acw))
    end
    
    return results
end


# ===== Get single subject-level ACW: median across ROIs per scan, then mean across scans =====
function get_subject_acw_from_scans(filepath; acw_type=:tau)
    scan_data = get_all_scans_acw(filepath, acw_type=acw_type)
    
    if isempty(scan_data)
        return NaN
    end
    
    acw_values = [s.acw for s in scan_data]
    
    # Mean across scans (scans are independent replicates)
    return mean(acw_values)
end


# ===== Returns all individual ROI tau values pooled across all scans for distribution analysis =====
function get_all_acw_values(filepath; acw_type=:tau)
    data = load(filepath)
    scans = data["scans"]
    idx = get_acw_index(acw_type)
    
    all_acw = Float64[]
    for scan in scans
        if !isempty(scan.acw_results)
            append!(all_acw, scan.acw_results[idx])
        end
    end
    return all_acw
end