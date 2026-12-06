module EnrichmentUtils
#= 
    This module contains a set of functions useful for calculating and plotting
    enrichment of peaks (from ChIP, ATAC, etc.) or calculating peak coverage
=#
using Printf
using Pipe
using PlotlyJS
using CategoricalArrays
using NaturalSort
using Interpolations
using HypothesisTests
using MultipleTesting
using Random
using Statistics
using DataFrames
using Combinatorics
using ..GenomeTypes
using ..GenomicData

const FLOAT_RE = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"
const LBOUND_RE = r"[\[(]{1}"
const UBOUND_RE = r"[\])]{1}"
const QUANT_RANGE_RE = r"^.*(?<lbound>[\[(]{1})\s*(?<lval>[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?)\s*,\s*(?<uval>[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?)\s*(?<ubound>[\])]{1})$"
const RANGE_PRECISION = 2  # Precision for rounding quantile range values

struct SignalDistribution
    mean::Float64
    std_dev::Float64
end

function _select_group_normalizer(global_means, group_index::Int)
    if global_means isa AbstractVector
        if group_index ∉ eachindex(global_means)
            error("global_means does not contain an entry for group_index=$group_index")
        end
        return global_means[group_index]
    end
    return global_means
end

function _apply_plot_normalization(
    mat::AbstractArray{<:Real},
    fold_change_over_mean::Bool,
    global_means,
    group_index::Int,
)
    if fold_change_over_mean
        if isnothing(global_means)
            mean_val = mean(mat)
            if !(isfinite(mean_val)) || mean_val == 0
                @warn "Cannot fold-change normalize: mean(mat) is non-finite or zero; skipping normalization."
                return mat
            end
            return mat ./ mean_val
        end

        norm_obj = _select_group_normalizer(global_means, group_index)
        if norm_obj isa SignalDistribution
            mean_val = norm_obj.mean
        elseif norm_obj isa Real
            mean_val = Float64(norm_obj)
        else
            error("Invalid global_means element type $(typeof(norm_obj)) for fold-change normalization")
        end
        if !(isfinite(mean_val)) || mean_val == 0
            @warn "Cannot fold-change normalize: mean value is non-finite or zero; skipping normalization."
            return mat
        end
        return mat ./ mean_val
    end

    # If fold-change is disabled, optionally z-score when a SignalDistribution is provided.
    if isnothing(global_means)
        return mat
    end
    norm_obj = _select_group_normalizer(global_means, group_index)
    if norm_obj isa SignalDistribution
        if !(isfinite(norm_obj.mean)) || !(isfinite(norm_obj.std_dev))
            @warn "Cannot z-score normalize: SignalDistribution contains non-finite values; skipping normalization."
            return mat
        end
        if norm_obj.std_dev <= 0
            @warn "Cannot z-score normalize: std_dev <= 0; skipping normalization."
            return mat
        end
        return (mat .- norm_obj.mean) ./ norm_obj.std_dev
    end
    return mat
end

function _apply_plot_normalization(
    val::Real,
    fold_change_over_mean::Bool,
    global_means,
    group_index::Int,
)
    if fold_change_over_mean
        if isnothing(global_means)
            return Float64(val)
        end

        norm_obj = _select_group_normalizer(global_means, group_index)
        if norm_obj isa SignalDistribution
            mean_val = norm_obj.mean
        elseif norm_obj isa Real
            mean_val = Float64(norm_obj)
        else
            error("Invalid global_means element type $(typeof(norm_obj)) for fold-change normalization")
        end
        if !(isfinite(mean_val)) || mean_val == 0
            @warn "Cannot fold-change normalize: mean value is non-finite or zero; skipping normalization."
            return Float64(val)
        end
        return Float64(val) / mean_val
    end

    if isnothing(global_means)
        return Float64(val)
    end
    norm_obj = _select_group_normalizer(global_means, group_index)
    if norm_obj isa SignalDistribution
        if !(isfinite(norm_obj.mean)) || !(isfinite(norm_obj.std_dev))
            @warn "Cannot z-score normalize: SignalDistribution contains non-finite values; skipping normalization."
            return Float64(val)
        end
        if norm_obj.std_dev <= 0
            @warn "Cannot z-score normalize: std_dev <= 0; skipping normalization."
            return Float64(val)
        end
        return (Float64(val) - norm_obj.mean) / norm_obj.std_dev
    end
    return Float64(val)
end

"""
    η²(kw_test::KruskalWallisTest)
Calculate eta-squared (η²) effect size from a Kruskal-Wallis test result.
"""
function η²(kw_test::KruskalWallisTest)
    H = kw_test.H
    N = sum(kw_test.n_i)
    k = length(kw_test.n_i)
    return (H - k + 1) / (N - k)
end

"""
    parse_quantile(q::String; digs::Int=RANGE_PRECISION)
Normalize a quantile-range label by rounding the numeric bounds to
`digs` decimal places while preserving the original bracket style. If
`q` does not match the expected pattern, it is returned unchanged and a
warning is emitted.
"""
function parse_quantile(q::String; digs::Int=RANGE_PRECISION)
    mat = match(QUANT_RANGE_RE, q)
    if mat === nothing
        @warn "Warning: label '$q' does not match the expected quantile range format. Keeping it as is."
        return q
    end
    lbound = mat["lbound"]
    lval = round(parse(Float64, mat["lval"]), digits=digs)
    uval = round(parse(Float64, mat["uval"]), digits=digs)
    ubound = mat["ubound"]
    return lbound * string(lval) * ", " * string(uval) * ubound
end
"""
    parse_quantile(labels::Vector{String}; digs::Int=3)
Vectorised variant of [`parse_quantile`](@ref) that processes each label
in `labels` and returns a new vector of formatted strings.
"""
parse_quantile(quant_labels::Vector{String}; digs::Int=3) = [parse_quantile(q, digs=digs) for q in quant_labels]
"""
    sortNparsequantrange(quant_labels::Vector{String}; digs::Int=RANGE_PRECISION)
Sort quantile-range labels using natural ordering and return a cleaned
representation with bounds rounded to `digs` decimal places. Labels that
do not match the expected pattern are kept verbatim and trigger a
warning.
"""
function sortNparsequantrange(quant_labels::Vector{String}; digs::Int=RANGE_PRECISION)
    # Sort by parsing the lower bound of each interval
    sorted_labels = sort(quant_labels, by = label -> begin
        mat = match(QUANT_RANGE_RE, label)
        mat === nothing ? Inf : parse(Float64, mat["lval"])
    end)
    ret_labels = String[]
    for label in sorted_labels
        mat = match(QUANT_RANGE_RE, label)
        if mat === nothing
            push!(ret_labels, label)
            @warn "Warning: label '$label' does not match the expected quantile range format. Keeping it as is."
            continue
        end
        lbound = mat["lbound"]
        ubound = mat["ubound"]
        lval = round(parse(Float64, mat["lval"]), digits=digs)
        uval = round(parse(Float64, mat["uval"]), digits=digs)
        temp_str = string(lbound, lval, ", ", uval, ubound)
        push!(ret_labels, temp_str)
    end
    return ret_labels
end
"""
    getrange(gene::Gene, range_type::String, use_binsignals::Bool=true)
Return a `UnitRange` describing the indices within the first `Region` of
`gene` that correspond to the requested `range_type`. Supported regions
include `"upstream"`, `"downstream"`, `"gene_body"`, `"promoter"`, and
`"first_exon"`. When `use_binsignals` is `true`, the range is verified
against the available binned signal; otherwise the continuous signal is
used. Errors are thrown when the requested interval cannot be satisfied
because the underlying data are too short or missing.
"""
function getrange(gene::Gene, range_type::String, use_binsignals::Bool=true)
    temp_gene_start = gene.gene_start
    temp_gene_end = gene.gene_end
    temp_region_start = gene.regions[1].region_start
    if use_binsignals
        if isempty(gene.regions[1].binsignals)
            error("missing 'binsignal' data for gene $(gene.id)")
        else
            sig_length = length(gene.regions[1].binsignals[1])
        end
    else
        if isempty(gene.regions[1].signals)
            error("missing 'signal' data for gene $(gene.id)")
        else
            sig_length = length(gene.regions[1].signals[1])
        end
    end
    if range_type == "upstream"
        if gene.strand == '+'
            if (temp_gene_start - temp_region_start) - 250 > 0
                return 1:((temp_gene_start - temp_region_start) - 250)
            else
                error("gene $(gene.id) has an upstream region less than 250 bp")
            end
        else
            if (temp_gene_end - temp_region_start) + 250 <= sig_length
                return ((temp_gene_end - temp_region_start) + 250):sig_length
            else
                error("gene $(gene.id) has an upstream region less than 250 bp")
            end
        end
    elseif range_type == "downstream"
        if gene.strand == '+'
            return (temp_gene_end - temp_region_start):sig_length
        else
            return 1:(temp_gene_start - temp_region_start)
        end
    elseif range_type == "gene_body"
        return (temp_gene_start - temp_region_start):(temp_gene_end - temp_region_start)
    elseif range_type == "promoter"
        if gene.strand == '+'
            reg_start = (temp_gene_start - temp_region_start) - 250
            reg_end = (temp_gene_start - temp_region_start) + 150
            if reg_start > 0 && reg_end <= sig_length
                return reg_start:reg_end
            else
                if reg_start <= 0
                    error("gene $(gene.id) has a promoter region less than or equal to 250 bp")
                else
                    error("gene $(gene.id) has a gene body less than 150 bp")
                end
            end
        else
            reg_end = (temp_gene_end - temp_region_start) + 250
            reg_start = (temp_gene_end - temp_region_start) - 150
            if reg_end <= sig_length && reg_start > 0
                return reg_start:reg_end
            else
                if reg_end > sig_length
                    error("gene $(gene.id) has a promoter region less than 250 bp")
                else
                    error("gene $(gene.id) has a gene body less than or equal to 150 bp")
                end
            end
        end 
    elseif range_type == "first_exon"
        if gene.strand == '+'
            reg_end = (temp_gene_start - temp_region_start) + 500
            reg_start = (temp_gene_start - temp_region_start)
            if reg_end <= sig_length
                return reg_start:reg_end
            else
                error("gene $(gene.id) has a first exon less than 500 bp")
            end
        else
            reg_end = (temp_gene_end - temp_region_start)
            reg_start = (temp_gene_end - temp_region_start) - 500
            if reg_start > 0
                return reg_start:reg_end
            else
                error("gene $(gene.id) has a first exon less than 500 bp")
            end
        end
    else
        error("Invalid peak range string. Must be one of \"downstream\", \"upstream\", \"promoter\", \"gene_body\", or \"first_exon\".")
    end
end
"""
    getsiginrange(gene::Gene, sig_range::GeneRange, sample_ind=1; peak_data::Bool=true, clamped::Bool=true, pad_clamped::Bool=true)
Retrieve the signal values for `gene` within `sig_range`, returning the
slice oriented 5'→3' regardless of strand. When `clamped` is `true`, out-
of-bounds indices are clipped (or padded with zeros when
`pad_clamped` is also `true`). Only peak (binned) signals are supported;
missing data yield an error, while unrecoverable bounds issues return
`missing`.
"""
function getsiginrange(gene::Gene, sig_range::GeneRange, sample_ind=1; peak_data::Bool=true, clamped::Bool=true, pad_clamped::Bool=true)
    if sample_ind ∉ 1:length(gene.samples)
        error("Invalid sample index for gene $(gene.id).")
    end
    # Get the signal vector
    if !peak_data
        error("not implemented")
    end
    if isempty(gene.regions[1].binsignals)
        error("No peak data for gene $(gene.id) in sample $sample_ind.")
    end
    signal = gene.strand == '+' ? gene.regions[1].binsignals[sample_ind] : reverse(gene.regions[1].binsignals[sample_ind])
    gene_len = gene.gene_end - gene.gene_start + 1
    tss = gene.strand == '+' ? (gene.gene_start - gene.regions[1].region_start) + 1 : (gene.regions[1].region_end - gene.gene_end) + 1
    tes = tss + gene_len - 1
    range_start = isa(sig_range.range_start, REGION) ? 1 : 
                   isa(sig_range.range_start, TES) ? tes + sig_range.start_offset :
                   isa(sig_range.range_start, TSS) && isa(sig_range.start_offset_type, PERCENTAGE) ? tss + round(Int, (gene_len / 100) * sig_range.start_offset) :
                   tss + sig_range.start_offset
    range_stop = isa(sig_range.range_stop, REGION) ? length(signal) : 
                 isa(sig_range.range_stop, TES) ? tes + sig_range.stop_offset :
                 isa(sig_range.range_stop, TSS) && isa(sig_range.stop_offset_type, PERCENTAGE) ? tss + round(Int, (gene_len / 100) * sig_range.stop_offset) :
                 tss + sig_range.stop_offset
    pad_left = 0
    pad_right = 0
    if clamped
        if pad_clamped
            start_clamped = clamp(range_start, 1, length(signal) + 1)
            stop_clamped = clamp(range_stop, 0, length(signal))
            pad_left = abs(start_clamped - range_start)
            pad_right = abs(stop_clamped - range_stop)
            range_start = start_clamped
            range_stop = stop_clamped
        else
            range_start = clamp(range_start, 1, length(signal) + 1)
            range_stop = clamp(range_stop, 0, length(signal))
        end
    end
    try
        return vcat(
            zeros(pad_left),
            signal[range_start:range_stop], 
            zeros(pad_right)
            )
    catch err
        if isa(err, BoundsError)
            return missing
        else
            throw(err)
        end
    end
end
"""
    siginrange(gene::Gene, sig_range::GeneRange, sample_ind=1; peak_data::Bool=true)
Return `true` if the requested `sig_range` can be extracted for `gene`
and `sample_ind`, otherwise return `false`. This helper mirrors
[`getsiginrange`](@ref) but avoids allocating the result, instead testing
whether the window lies within available signal bounds.
"""
function siginrange(gene::Gene, sig_range::GeneRange, sample_ind=1; peak_data::Bool=true)
    if sample_ind ∉ 1:length(gene.samples)
        error("Invalid sample index for gene $(gene.id).")
    end
    # Get the signal vector
    if !peak_data
        error("not implemented")
    end
    if isempty(gene.regions[1].binsignals)
        error("No peak data for gene $(gene.id) in sample $sample_ind.")
    end
    signal = gene.strand == '+' ? gene.regions[1].binsignals[sample_ind] : reverse(gene.regions[1].binsignals[sample_ind])
    gene_len = gene.gene_end - gene.gene_start + 1
    tss = gene.strand == '+' ? (gene.gene_start - gene.regions[1].region_start) + 1 : (gene.regions[1].region_end - gene.gene_end) + 1
    tes = gene.strand == '+' ? (gene.gene_end - gene.regions[1].region_start) + 1 : (gene.regions[1].region_end - gene.gene_start) + 1
    range_start = isa(sig_range.range_start, REGION) ? 1 + sig_range.start_offset : 
                   isa(sig_range.range_start, TES) ? tes + sig_range.start_offset :
                   isa(sig_range.range_start, TSS) && isa(sig_range.start_offset_type, PERCENTAGE) ? tss + round(Int, gene_len / sig_range.start_offset * 100) :
                   tss + sig_range.start_offset
    range_stop = isa(sig_range.range_stop, REGION) ? length(signal) + sig_range.stop_offset : 
                 isa(sig_range.range_stop, TES) ? tes + sig_range.stop_offset :
                 isa(sig_range.range_stop, TSS) && isa(sig_range.stop_offset_type, PERCENTAGE) ? tss + round(Int, gene_len / sig_range.stop_offset * 100) :
                 tss + sig_range.stop_offset
    try 
        sig = signal[range_start:range_stop]
        return true
    catch err
        if isa(err, BoundsError)
            return false
        else
            throw(err)
        end
    end
end
"""
    to_percent(signal_vec::Vector{<:Real})
Resample `signal_vec` to 100 evenly spaced points using linear
interpolation. The resulting vector represents the signal in percentage
space (0–100%) along the original interval.
"""
function to_percent(signal_vec::Vector{R}) where R <: Union{Real}
    n = length(signal_vec)
    if n <= 1
        fill_val = n == 0 ? 0.0 : Float64(signal_vec[1])
        return fill(fill_val, 100)
    end
    signal_interp = interpolate((1:n,), Float64.(signal_vec), Gridded(Linear()))
    new_inds = range(1, stop=n, length=100)
    return collect(signal_interp.(new_inds))
end
"""
    findcombinations(qualified_genes::Vector{Gene}, sample_inds::Vector{Tuple}, peak_type_names::Vector{String}, peak_range; print_only::Bool=false)
Determine combinatorial peak presence across groups of samples for each
gene in `qualified_genes`. Sample indices for each peak type are provided
in `sample_inds`, with matching labels in `peak_type_names`. The signal
can be evaluated over a named gene region or a supplied range object.
When `print_only` is `true`, summaries are printed instead of returned.
Non-informative genes (genes lacking peaks in all samples) are filtered
out by design.

# Arguments
- `qualified_genes::Vector{Gene}`: Genes to analyze for peak combinations
- `sample_inds::Vector{Tuple}`: Vector of tuples, where each tuple contains sample indices for a peak type
- `peak_type_names::Vector{String}`: Labels for each peak type (must match length of `sample_inds`)
- `peak_range::Union{AbstractRange, String}`: Region to evaluate (either a range or one of "downstream", "upstream", "promoter", "gene_body", "first_exon")
- `print_only::Bool`: If `true`, print summaries instead of returning DataFrame
"""
function findcombinations(qualified_genes::Vector{Gene}, sample_inds::Vector{T}, peak_type_names::Vector{String}, peak_range::Union{R, String}; print_only::Bool=false) where {T <: Tuple{Vararg{Int}}, R <: AbstractRange} 
    n_peak_types = length(sample_inds)
    n_genes = length(qualified_genes)
    peak_name_combos = collect(powerset(peak_type_names, 1))
    peak_name_combos = map(x -> reduce(*, x), peak_name_combos)
    peak_num_combos = collect(powerset(1:n_peak_types, 1))
    overlap_df = hcat(DataFrame("GeneID" => [gene.id for gene in qualified_genes]), DataFrame([combo => BitVector(zeros(n_genes)) for combo in peak_name_combos]))
    temp_enrich_vec = BitVector(zeros(n_peak_types))
    to_exclude = Int[]
    if typeof(peak_range) == String
        lowercase(peak_range) in ["downstream", "upstream", "promoter", "gene_body", "first_exon"] ? nothing : error("Invalid peak range string. Must be one of \"downstream\", \"upstream\", \"promoter\", \"gene_body\", or \"first_exon\".") 
        for i in eachindex(qualified_genes)
            temp_range = getrange(qualified_genes[i], peak_range)
            for n in 1:n_peak_types
                for k in sample_inds[n]
                    temp_enrich_vec[n] = sum(qualified_genes[i].regions[1].binsignals[k][temp_range]) > 0                    
                end
                # temp_enrich_vec[n] /= length(sample_inds[n])
            end
            for j in 1:(size(overlap_df, 2) - 1)
                overlap_df[i, j+1] = reduce(&, temp_enrich_vec[peak_num_combos[j]])
            end
            temp_enrich_vec .= 0
        end
    else
        for i in eachindex(qualified_genes)
            for n in 1:n_peak_types
                for k in sample_inds[n]
                    if qualified_genes[i].strand == '+'
                        temp_enrich_vec[n] = sum(qualified_genes[i].regions[1].binsignals[k][peak_range]) > 0 
                    else
                        temp_enrich_vec[n] = sum(reverse(qualified_genes[i].regions[1].binsignals[k])[peak_range]) > 0 
                    end
                end
                # temp_enrich_vec[n] /= length(sample_inds[n])
            end
            for j in 1:(size(overlap_df, 2) - 1)
                overlap_df[i, j+1] = reduce(&, temp_enrich_vec[peak_num_combos[j]])
            end
            temp_enrich_vec .= 0
        end
    end
    if print_only
        comb_perc_med = map(x -> median(x[x .!= 0]), eachcol(overlap_df)[2:end])
        comb_perc_mean = map(x -> mean(x[x .!= 0]), eachcol(overlap_df)[2:end])
        for i in 1:length(comb_perc_med)
            println("$(names(overlap_df)[i+1]) median enrichment: $(comb_perc_med[i])")
            println("$(names(overlap_df)[i+1]) mean enrichment: $(comb_perc_mean[i])")
        end
    else
        return overlap_df[Not(to_exclude),:]
    end
end
"""
    combination_prop(gene_list::Vector{Gene}, comb_ind_tuples::Vector{Tuple}, region, sample_names::Vector{String})
Summarise the proportion of genes exhibiting each combinatorial peak
pattern returned by [`findcombinations`](@ref). The region of interest
may be provided by name or as an explicit range. The resulting data
frame includes proportions for every combination and appends the total
gene count.
"""
function combination_prop(gene_list::Vector{Gene}, 
    comb_ind_tuples::Vector{T}, 
    region::Union{String, R}, 
    sample_names::Vector{String}) where {T <: Tuple, R <: UnitRange}    
    comb_df = findcombinations(gene_list, comb_ind_tuples, sample_names, region)
    n_genes = length(gene_list)
    combination_prop = map(col -> sum(col)/length(col), eachcol(comb_df)[2:end])
    combination_names = names(comb_df)[2:end]
    comb_df_summary_all = DataFrame("CombName" => [combination_names[i] for i in eachindex(combination_names)], "CombProp" => [combination_prop[i] for i in eachindex(combination_prop)])
    comb_df_summary_all = vcat(comb_df_summary_all, DataFrame("CombName" => "n genes", "CombProp" => n_genes))
    return comb_df_summary_all    
end
"""
    plot_enrich_region(paralog_df::DataFrame, gene_list::Vector{Gene}, sample_groups, group_regions; kwargs...)
Generate heatmaps of positional enrichment for groups of samples across
specified `GeneRange`s. Quantile bins are derived from `paralog_df`, and
plots can be saved or returned (`return_figs=true`). Optional keywords
control fold-change normalisation, global means, z-score limits, and the
column used as the independent variable.

# Arguments
- `paralog_df::DataFrame`: DataFrame containing gene information with quantile or categorical data in column specified by `target_var_col`
- `gene_list::Vector{Gene}`: Genes to plot enrichment for
- `sample_groups::Vector`: Vector of sample index tuples or vectors for grouping
- `group_regions::Vector{GeneRange}`: Regions to plot for each sample group
- `group_regions::Vector{GeneRange}`: Regions to plot for each sample group
- `fold_change_over_mean::Bool`: If `true`, normalize by the mean (fold-change). If `false` and `global_means` is a `SignalDistribution`, use z-score normalization.
- `global_means::Union{Nothing, Float64, Vector{Float64}, SignalDistribution, Vector{SignalDistribution}}`: Global mean value(s) or distribution(s) used for normalization
- `z_min::Int`: Minimum z-axis value for color scale
- `z_max::Int`: Maximum z-axis value for color scale
- `return_figs::Bool`: If `true`, return plot objects instead of displaying
- `save_plots::Bool`: If `true`, save plots to disk
- `target_var_col`: Column index or name in `paralog_df` containing the grouping variable
- `n_bins::Int=10`: Number of quantile bins of the grouping variable (fewer if ties make that many impossible)
- `plot_save_dir::String`: Directory to save plots to
"""
function plot_enrich_region(
    paralog_df::DataFrame, 
    gene_list::Vector{G}, 
    sample_groups::Vector{T}, 
    group_regions::Vector{GeneRange}; 
    fold_change_over_mean::Bool=false, 
    global_means::Union{Nothing, Float64, Vector{Float64}, SignalDistribution, Vector{SignalDistribution}}=nothing,
    z_min::Int=0, z_max::Int=4,
    return_figs::Bool=false,
    save_plots::Bool=false,
    target_var_col=3,
    n_bins::Int=10,
    plot_save_dir::String=".") where {T <: Union{Tuple, Vector{Int}}, G <: Gene}

    fig_vec = [GenericTrace[], Layout[]]
    for (i, sample_inds) in enumerate(sample_groups) 
        n_quantiles = n_bins
        sample_name = gene_list[1].samples[sample_inds[1]]
        gene_ds_quantile_labels = String[]
        gene_ds_quantiles = Int[]
        quantile_legend = String[]
        while n_quantiles > 1
            gene_ds_quantile_labels = cut(paralog_df[!,target_var_col], n_quantiles)
            if unique(gene_ds_quantile_labels) |> length == n_quantiles
                gene_ds_quantiles = levelcode.(gene_ds_quantile_labels)
                quantile_legend = sortNparsequantrange(string.(unique(gene_ds_quantile_labels)))
                break
            else
                n_quantiles -= 1
            end
        end
        if isempty(gene_ds_quantile_labels)
            println("ERROR: No quantiles could be created for $sample_name.")
            continue
        end
        n_quantiles = length(unique(gene_ds_quantiles))
        x_range = GenomeTypes.to_vector(group_regions[i])
        positional_count_mat = zeros(length(x_range), n_quantiles)
        for d in 1:n_quantiles
            # Find the indices of all the gene pairs in the paralog df whose ds is in quantile 'd'.
            # Stop after identifying ⌊n pairs / 2⌋ pairs and their associated indices in the 
            # 'gene_list'. 
            gene_pair_inds = findall(gene_ds_quantiles .== d)
            # shuffle!(gene_pair_inds)
            qual_gene_ind_pairs = Vector{Tuple{Int, Int}}()
            # max_pairs = length(gene_pair_inds)
            for ind in gene_pair_inds
                gene_1 = paralog_df[ind, 1]
                gene_2 = paralog_df[ind, 2]
                qual_gene_1_ind = findfirst([gene.id == gene_1 for gene in gene_list])
                qual_gene_2_ind = findfirst([gene.id == gene_2 for gene in gene_list])
                if !(isnothing(qual_gene_1_ind)) && !(isnothing(qual_gene_2_ind))
                    push!(qual_gene_ind_pairs, (qual_gene_1_ind, qual_gene_2_ind))
                end
                # if length(qual_gene_ind_pairs) >= max_pairs
                #     break
                # end
            end
            for g in eachindex(qual_gene_ind_pairs)
                temp_gene = gene_list[qual_gene_ind_pairs[g][1]]
                temp_paralog = gene_list[qual_gene_ind_pairs[g][2]]
                gene_pos_count = [getsiginrange(temp_gene, group_regions[i], sample_ind) for sample_ind in sample_inds]
                paralog_pos_count = [getsiginrange(temp_paralog, group_regions[i], sample_ind) for sample_ind in sample_inds]
                if any(ismissing.(gene_pos_count)) || any(ismissing.(paralog_pos_count))
                    @warn "skipping gene pair $(temp_gene.id) - $(temp_paralog.id) because of missing data in specified range."
                    continue
                end
                gene_pos_count = mean(reduce(hcat, gene_pos_count), dims=2)[:,1]
                paralog_pos_count = mean(reduce(hcat, paralog_pos_count), dims=2)[:,1]
                positional_count_mat[:,d] .= positional_count_mat[:,d] .+ mean([gene_pos_count paralog_pos_count], dims=2)[:,1]
            end
            positional_count_mat[:,d] .= positional_count_mat[:,d] ./ length(qual_gene_ind_pairs)
        end
        positional_count_mat = _apply_plot_normalization(positional_count_mat, fold_change_over_mean, global_means, i)
        layout_1 = Layout(
            xaxis_side="bottom",
            title="$sample_name positional enrichment vs. ds $n_quantiles-quantile",
            width=1500,
            height=750,
        )
        if save_plots
            savefig(plot(heatmap(x=x_range, y=quantile_legend, z=positional_count_mat', zmin=z_min, zmax=z_max), layout_1), joinpath(plot_save_dir, "$(sample_name)_positional_enrichment_vs_ds_quantile_$(n_quantiles)_quantiles_heatmap.html"))
        end
        if return_figs
            push!(fig_vec[1], 
                heatmap(
                    x=x_range,
                    y=quantile_legend,
                    z=positional_count_mat',
                    zmin=z_min,
                    zmax=z_max,
                    # colorscale=[[0, "rgb(255,255,255)"], [1, "rgb(255,0,0)"]]),
                ))
            push!(fig_vec[2], layout_1)
        else
            display(
                plot(
                    heatmap(
                        x=x_range,
                        y=quantile_legend,
                        z=positional_count_mat',
                        zmin=z_min,
                        zmax=z_max,
                        # colorscale=[[0, "rgb(255,255,255)"], [1, "rgb(255,0,0)"]]),
                    ), layout_1
                )
            )
        end
    end
    if return_figs
        return fig_vec
    end
end
"""
    plot_enrich_percent(paralog_df::DataFrame, gene_list::Vector{Gene}, sample_groups; kwargs...)
Create percent-normalised enrichment plots for each `sample_groups`
entry, summarising signal over 100 evenly spaced bins. Keyword
arguments mirror [`plot_enrich_region`](@ref), enabling fold-change
normalisation, z-score scaling, and optional plot persistence.

# Arguments
- `paralog_df::DataFrame`: DataFrame containing gene information with quantile or categorical data in column specified by `target_var_col`
- `gene_list::Vector{Gene}`: Genes to plot enrichment for
- `sample_groups::Vector`: Vector of sample index tuples or vectors for grouping
- Additional keyword arguments: see [`plot_enrich_region`](@ref)
"""
function plot_enrich_percent(
    paralog_df::DataFrame, 
    gene_list::Vector{G}, 
    sample_groups::Vector{T}; 
    fold_change_over_mean::Bool=false, 
    global_means::Union{Nothing, Float64, Vector{Float64}, SignalDistribution, Vector{SignalDistribution}}=nothing,
    z_min::Int=0, z_max::Int=4,
    return_figs::Bool=false,
    save_plots::Bool=false,
    target_var_col::Int=3,
    n_bins::Int=10,
    plot_save_dir::String="."
    ) where {T <: Union{Tuple, Vector{Int}}, G <: Gene}
    fig_vec = [GenericTrace[], Layout[]]
    for (i, sample_inds) in enumerate(sample_groups) 
        n_quantiles = n_bins
        sample_name = gene_list[1].samples[sample_inds[1]]
        gene_ds_quantile_labels = String[]
        gene_ds_quantiles = Int[]
        quantile_legend = String[]
        while n_quantiles > 1
            gene_ds_quantile_labels = cut(paralog_df[!,target_var_col], n_quantiles)
            if unique(gene_ds_quantile_labels) |> length == n_quantiles
                gene_ds_quantiles = levelcode.(gene_ds_quantile_labels)
                quantile_legend = sortNparsequantrange(string.(unique(gene_ds_quantile_labels)))
                break
            else
                n_quantiles -= 1
            end
        end
        if isempty(gene_ds_quantile_labels)
            println("ERROR: No quantiles could be created for $sample_name.")
            continue
        end
        n_quantiles = length(unique(gene_ds_quantiles))
        x_range = 1:100
        positional_count_mat = zeros(length(x_range), n_quantiles)
        for d in 1:n_quantiles
            gene_pair_inds = findall(gene_ds_quantiles .== d)
            qual_gene_ind_pairs = Vector{Tuple{Int, Int}}()
            for ind in gene_pair_inds
                gene_1 = paralog_df[ind, 1]
                gene_2 = paralog_df[ind, 2]
                qual_gene_1_ind = findfirst([gene.id == gene_1 for gene in gene_list])
                qual_gene_2_ind = findfirst([gene.id == gene_2 for gene in gene_list])
                if !(isnothing(qual_gene_1_ind)) && !(isnothing(qual_gene_2_ind))
                    push!(qual_gene_ind_pairs, (qual_gene_1_ind, qual_gene_2_ind))
                end
            end
            for g in eachindex(qual_gene_ind_pairs)
                temp_gene = gene_list[qual_gene_ind_pairs[g][1]]
                temp_paralog = gene_list[qual_gene_ind_pairs[g][2]]
                gene_pos_count = [getsiginrange(temp_gene, GeneRange(TSS(), TES(), 0, 0), sample_ind) for sample_ind in sample_inds]
                paralog_pos_count = [getsiginrange(temp_paralog, GeneRange(TSS(), TES(), 0, 0), sample_ind) for sample_ind in sample_inds]
                if any(ismissing.(gene_pos_count)) || any(ismissing.(paralog_pos_count))
                    @warn "skipping gene pair $(temp_gene.id) - $(temp_paralog.id) because of missing data in specified range."
                    continue
                end
                gene_pos_count = to_percent(mean(reduce(hcat, gene_pos_count), dims=2)[:,1])
                paralog_pos_count = to_percent(mean(reduce(hcat, paralog_pos_count), dims=2)[:,1])
                positional_count_mat[:,d] .= positional_count_mat[:,d] .+ mean([gene_pos_count paralog_pos_count], dims=2)[:,1]
            end
            positional_count_mat[:,d] .= positional_count_mat[:,d] ./ length(qual_gene_ind_pairs)
        end
        positional_count_mat = _apply_plot_normalization(positional_count_mat, fold_change_over_mean, global_means, i)
        layout_1 = Layout(
            xaxis_side="bottom",
            title="$sample_name positional enrichment vs. ds $n_quantiles-quantile",
            width=1500,
            height=750,
        )
        if save_plots
            savefig(
                plot(
                    heatmap(
                        x=x_range, 
                        y=quantile_legend, 
                        z=positional_count_mat', 
                        zmin=z_min, 
                        zmax=z_max
                    ), 
                layout_1
                ), 
                joinpath(
            plot_save_dir, 
            "$(sample_name)_positional_enrichment_vs_ds_quantile_$(n_quantiles)_quantiles_heatmap.html"))
        end
        if return_figs
            push!(fig_vec[1],
                heatmap(
                    x=x_range,
                    y=quantile_legend,
                    z=positional_count_mat',
                    zmin=z_min,
                    zmax=z_max,
                ))
            push!(fig_vec[2], layout_1)
        else
            display(
                plot(
                    heatmap(
                        x=x_range,
                        y=quantile_legend,
                        z=positional_count_mat',
                        zmin=z_min,
                        zmax=z_max,
                    ), layout_1
                )
            )
        end
    end
    if return_figs
        return fig_vec
    end
end
"""
    plot_enrich_expr_region(expr_df::DataFrame, gene_list::Vector{Gene}, sample_groups, group_regions; kwargs...)
Create enrichment plots derived from expression data, stratifying genes
according to expression quantiles and evaluating signal across the
regions provided in `group_regions`. Keyword arguments align with
[`plot_enrich_region`](@ref).

# Arguments
- `expr_df::DataFrame`: DataFrame containing expression data with a `GeneID` column and expression values in subsequent columns
- `gene_list::Vector{Gene}`: Genes to plot enrichment for
- `sample_groups::Vector`: Vector of sample index tuples or vectors for grouping
- `group_regions::Vector{GeneRange}`: Regions to plot for each sample group
- Additional keyword arguments: see [`plot_enrich_region`](@ref)
"""
function plot_enrich_expr_region(
    expr_df::DataFrame, 
    gene_list::Vector{G}, 
    sample_groups::Vector{T}, 
    group_regions::Vector{GeneRange}; 
        fold_change_over_mean::Bool=false, 
        global_means::Union{Nothing, Float64, Vector{Float64}, SignalDistribution, Vector{SignalDistribution}}=nothing,
        z_min::Int=0, z_max::Int=4,
        return_figs::Bool=false,
        save_plots::Bool=false,
        plot_save_dir::String=".") where {T <: Union{Tuple, Vector{Int}}, G <: Gene}

    fig_vec = [GenericTrace[], Layout[]]
    for (i, sample_inds) in enumerate(sample_groups) 
        sample_name = gene_list[1].samples[sample_inds[1]]
        n_quantiles = 10
        gene_expr_quantile_labels = String[]
        gene_expr_quantiles = Int[]
        quantile_legend = String[]
        while n_quantiles > 1
            gene_expr_quantile_labels = cut(expr_df.Avg, n_quantiles)
            if unique(gene_expr_quantile_labels) |> length == n_quantiles
                gene_expr_quantiles = levelcode.(gene_expr_quantile_labels)
                quantile_legend = sortNparsequantrange(string.(unique(gene_expr_quantile_labels)))
                break
            else
                n_quantiles -= 1
            end
        end
        if isempty(gene_expr_quantile_labels)
            println("ERROR: No quantiles could be created for $sample_name.")
            continue
        end
        expr_df_quantiles = @pipe copy(expr_df) |> insertcols!(_, :quantile => gene_expr_quantiles)
        n_quantiles = length(unique(gene_expr_quantiles))
        x_range = GenomeTypes.to_vector(group_regions[i])
        positional_count_mat = zeros(length(x_range), n_quantiles)
        for d in 1:n_quantiles
            gene_inds = findall(expr_df_quantiles.quantile .== d)
            qual_genes = [gene for gene in gene_list if gene.id in expr_df_quantiles[gene_inds, :GeneID]]
            for gene in qual_genes
                gene_sample_counts = [getsiginrange(gene, group_regions[i], sample_ind) for sample_ind in sample_inds]
                if any(ismissing.(gene_sample_counts))
                    @warn "skipping gene $(gene.id) because it is missing data in one or more samples in the specified range."
                    continue
                end
                pair_pos_count = mean(reduce(hcat, gene_sample_counts), dims=2)[:,1]
                positional_count_mat[:,d] .= positional_count_mat[:,d] .+ pair_pos_count
            end
            positional_count_mat[:,d] .= positional_count_mat[:,d] ./ length(qual_genes)
        end
        positional_count_mat = _apply_plot_normalization(positional_count_mat, fold_change_over_mean, global_means, i)
        layout_1 = Layout(
            xaxis_side="bottom",
            title="$sample_name positional enrichment vs. expr $n_quantiles-quantile",
            width=1500,
            height=750,
        )
        if save_plots
            savefig(plot(heatmap(x=x_range, y=quantile_legend, z=positional_count_mat', zmin=z_min, zmax=z_max), layout_1), joinpath(plot_save_dir, "$(sample_name)_positional_enrichment_vs_expr_quantile_$(n_quantiles)_quantiles_heatmap.html"))
        end
        if return_figs
            push!(fig_vec[1], 
                heatmap(
                    x=x_range,
                    y=quantile_legend,
                    z=positional_count_mat',
                    zmin=z_min,
                    zmax=z_max,
                    # colorscale=[[0, "rgb(255,255,255)"], [1, "rgb(255,0,0)"]]),
                ))
            push!(fig_vec[2], layout_1)
        else
            display(
                plot(
                    heatmap(
                        x=x_range,
                        y=quantile_legend,
                        z=positional_count_mat',
                        zmin=z_min,
                        zmax=z_max,
                        # colorscale=[[0, "rgb(255,255,255)"], [1, "rgb(255,0,0)"]]),
                    ), layout_1
                )
            )
        end
    end
    if return_figs
        return fig_vec
    end
end
"""
    plot_enrich_expr_percent(expr_df::DataFrame, gene_list::Vector{Gene}, sample_groups; kwargs...)
Percent-normalised variant of [`plot_enrich_expr_region`](@ref) that
condenses expression signals into 100 evenly spaced bins before
plotting. Accepts the same keyword arguments for controlling scaling
and plot export.

# Arguments
- `expr_df::DataFrame`: DataFrame containing expression data with a `GeneID` column and expression values in subsequent columns
- `gene_list::Vector{Gene}`: Genes to plot enrichment for
- `sample_groups::Vector`: Vector of sample index tuples or vectors for grouping
- Additional keyword arguments: see [`plot_enrich_region`](@ref)
"""
function plot_enrich_expr_percent(
    expr_df::DataFrame, 
    gene_list::Vector{G}, 
    sample_groups::Vector{T}; 
    fold_change_over_mean::Bool=false, 
    global_means::Union{Nothing, Float64, Vector{Float64}, SignalDistribution, Vector{SignalDistribution}}=nothing,
    z_min::Int=0, z_max::Int=4,
    return_figs::Bool=false,
    save_plots::Bool=false,
    plot_save_dir::String=".") where {T <: Union{Tuple, Vector{Int}}, G <: Gene}
    fig_vec = [GenericTrace[], Layout[]]
    for (i, sample_inds) in enumerate(sample_groups) 
        sample_name = gene_list[1].samples[sample_inds[1]]
        n_quantiles = 10
        gene_expr_quantile_labels = String[]
        gene_expr_quantiles = Int[]
        quantile_legend = String[]
        while n_quantiles > 1
            gene_expr_quantile_labels = cut(expr_df.Avg, n_quantiles)
            if unique(gene_expr_quantile_labels) |> length == n_quantiles
                gene_expr_quantiles = levelcode.(gene_expr_quantile_labels)
                quantile_legend = sortNparsequantrange(string.(unique(gene_expr_quantile_labels)))
                break
            else
                n_quantiles -= 1
            end
        end
        if isempty(gene_expr_quantile_labels)
            println("ERROR: No quantiles could be created for $sample_name.")
            continue
        end
        expr_df_quantiles = @pipe copy(expr_df) |> insertcols!(_, :quantile => gene_expr_quantiles)
        n_quantiles = length(unique(gene_expr_quantiles))
        x_range = 1:100
        positional_count_mat = zeros(length(x_range), n_quantiles)
        for d in 1:n_quantiles
            gene_inds = findall(expr_df_quantiles.quantile .== d)
            qual_genes = [gene for gene in gene_list if gene.id in expr_df_quantiles[gene_inds, :GeneID]]
            for gene in qual_genes
                gene_sample_counts = [getsiginrange(gene, GeneRange(TSS(), TES(), 0, 0), sample_ind) for sample_ind in sample_inds]
                if any(ismissing.(gene_sample_counts))
                    @warn "skipping gene $(gene.id) because it is missing data in one or more samples in the specified range."
                    continue
                end
                pos_count = to_percent(mean(reduce(hcat, gene_sample_counts), dims=2)[:,1])
                if any(isnan.(pos_count)) # DEBUG REMOVE
                    return gene, sample_inds, gene_sample_counts # DEBUG REMOVE
                end # DEBUG REMOVE
                positional_count_mat[:,d] .= positional_count_mat[:,d] .+ pos_count
            end
            positional_count_mat[:,d] .= positional_count_mat[:,d] ./ length(qual_genes)
        end
        positional_count_mat = _apply_plot_normalization(positional_count_mat, fold_change_over_mean, global_means, i)
        layout_1 = Layout(
            xaxis_side="bottom",
            title="$sample_name positional enrichment vs. expr $n_quantiles-quantile",
            width=1500,
            height=750,
        )
        if save_plots
            savefig(plot(heatmap(x=x_range, y=quantile_legend, z=positional_count_mat', zmin=z_min, zmax=z_max), layout_1), joinpath(plot_save_dir, "$(sample_name)_positional_enrichment_vs_expr_quantile_$(n_quantiles)_quantiles_heatmap.html"))
        end
        if return_figs
            push!(fig_vec[1], 
                heatmap(
                    x=x_range,
                    y=quantile_legend,
                    z=positional_count_mat',
                    zmin=z_min,
                    zmax=z_max,
                    # colorscale=[[0, "rgb(255,255,255)"], [1, "rgb(255,0,0)"]]),
                ))
            push!(fig_vec[2], layout_1)
        else
            display(
                plot(
                    heatmap(
                        x=x_range,
                        y=quantile_legend,
                        z=positional_count_mat',
                        zmin=z_min,
                        zmax=z_max,
                        # colorscale=[[0, "rgb(255,255,255)"], [1, "rgb(255,0,0)"]]),
                    ), layout_1
                )
            )
        end
    end
    if return_figs
        return fig_vec
    end
end
"""
    plot_bar(paralog_df::DataFrame, gene_list::Vector{Gene}, sample_ind_groups, region_list, global_means, y_range; kwargs...)
Generate summary plots for each region, aggregating average signal across
`sample_ind_groups`. Results can be returned, saved, oriented
horizontally, or rendered as box plots depending on keyword arguments.
If `fold_change_over_mean=true`, `global_means` provides the baseline for
fold-change calculations. If `fold_change_over_mean=false` and
`global_means` contains `SignalDistribution` entries, values are
z-score normalised.

# Arguments
- `paralog_df::DataFrame`: DataFrame containing gene information with quantile or categorical data in column specified by `target_var_col`
- `gene_list::Vector{Gene}`: Genes to include in the plots
- `sample_ind_groups::Vector`: Vector of sample index tuples or vectors for grouping
- `region_list::Vector{GeneRange}`: Regions to aggregate signal over
- `global_means::AbstractVector{<:Union{Float64, SignalDistribution}}`: Mean values (or distributions) for normalization
- `y_range::Union{Nothing, Vector{Int}}`: Y-axis range for plots (or `nothing` to auto-scale)
- Additional keyword arguments control plot style and output
"""
function plot_bar(paralog_df::DataFrame, 
                  gene_list::Vector{G},
                  sample_ind_groups::Vector{T},
                  region_list::Vector{GeneRange},
                  global_means::Vector{Float64},
                  y_range::Union{Nothing, Vector{Int}},
                  return_figs::Bool=true,
                  horizontal::Bool=false,
                  save_plots::Bool=false,
                  box_plots::Bool=true,
                  ind_var_col=3,
                  plot_save_dir::String=".") where {T <: Union{Tuple, Vector{Int}}, G <: Gene}
    return plot_bar(
        paralog_df,
        gene_list,
        sample_ind_groups,
        region_list,
        global_means,
        y_range;
        fold_change_over_mean=true,
        return_figs=return_figs,
        horizontal=horizontal,
        save_plots=save_plots,
        box_plots=box_plots,
        ind_var_col=ind_var_col,
        plot_save_dir=plot_save_dir,
    )
end

function plot_bar(paralog_df::DataFrame, 
                  gene_list::Vector{G},
                  sample_ind_groups::Vector{T},
                  region_list::Vector{GeneRange},
                  global_means::AbstractVector{<:Union{Float64, SignalDistribution}},
                  y_range::Union{Nothing, Vector{Int}};
                  fold_change_over_mean::Bool=true,
                  return_figs::Bool=true,
                  horizontal::Bool=false,
                  save_plots::Bool=false,
                  box_plots::Bool=true,
                  ind_var_col=3,
                  n_bins::Int=10,
                  plot_save_dir::String=".") where {T <: Union{Tuple, Vector{Int}}, G <: Gene}
    @assert length(region_list) == length(global_means) == length(sample_ind_groups) "length of 'region_list', 'global_means', and 'sample_ind_groups' must be equal."
    fig_vec = return_figs ? [GenericTrace[], Layout[]] : nothing
    p_values = []
    means_vecs = Vector{Vector{Vector{Float64}}}() # DEBUG REMOVE
    for (r, sample_inds) in enumerate(sample_ind_groups)
        n_quantiles = n_bins
        sample_name = gene_list[1].samples[sample_inds[1]]
        gene_ds_quantile_labels = String[]
        gene_ds_quantiles = Int[]
        quantile_legend = String[]
        while n_quantiles > 1
            gene_ds_quantile_labels = cut(paralog_df[!,ind_var_col], n_quantiles)
            if unique(gene_ds_quantile_labels) |> length == n_quantiles
                gene_ds_quantiles = levelcode.(gene_ds_quantile_labels)
                quantile_legend = sortNparsequantrange(string.(unique(gene_ds_quantile_labels)))
                break
            else
                n_quantiles -= 1
            end
        end
        if isempty(gene_ds_quantile_labels)
            println("ERROR: No quantiles could be created for $sample_name.")
            continue
        end
        n_quantiles = length(unique(gene_ds_quantiles))
        pair_means = [Vector{Float64}() for i in 1:n_quantiles]
        for d in 1:n_quantiles
            gene_pair_inds = findall(gene_ds_quantiles .== d)
            qual_gene_ind_pairs = Vector{Tuple{Int, Int}}()
            for ind in gene_pair_inds
                gene_1 = paralog_df[ind, 1]
                gene_2 = paralog_df[ind, 2]
                qual_gene_1_ind = findfirst([gene.id == gene_1 for gene in gene_list])
                qual_gene_2_ind = findfirst([gene.id == gene_2 for gene in gene_list])
                if !(isnothing(qual_gene_1_ind)) && !(isnothing(qual_gene_2_ind))
                    push!(qual_gene_ind_pairs, (qual_gene_1_ind, qual_gene_2_ind))
                end
            end
            for i in eachindex(qual_gene_ind_pairs)
                gene_sigs = [getsiginrange(gene_list[qual_gene_ind_pairs[i][1]], region_list[r], sample_ind) for sample_ind in sample_inds]
                if !any(ismissing.(gene_sigs))
                    pair_pos_count_gene = mean(reduce(vcat, gene_sigs))
                end
                paralog_sigs = [getsiginrange(gene_list[qual_gene_ind_pairs[i][2]], region_list[r], sample_ind) for sample_ind in sample_inds]
                if !any(ismissing.(paralog_sigs))
                    pair_pos_count_paralog = mean(reduce(vcat, paralog_sigs))
                end
                if !any(ismissing.(gene_sigs)) && !any(ismissing.(paralog_sigs))
                    pair_average = mean([pair_pos_count_gene, pair_pos_count_paralog])
                    push!(pair_means[d], _apply_plot_normalization(pair_average, fold_change_over_mean, global_means, r))
                else
                    @warn "skipping $(gene_list[qual_gene_ind_pairs[i][1]].id) and $(gene_list[qual_gene_ind_pairs[i][2]].id)
                    One or both genes do not have data in the specified region for samples $(gene_list[qual_gene_ind_pairs[i][2]].samples[sample_inds])."
                end
            end
        end
        quant_ranges = String[]
        for d in 1:n_quantiles
            gene_pair_inds = findall(gene_ds_quantiles .== d)
            quant_min = minimum(paralog_df[!,ind_var_col][gene_pair_inds])
            quant_max = maximum(paralog_df[!,ind_var_col][gene_pair_inds])
            if d == n_quantiles
                quant_range = @sprintf("[%.2f - %.2f]", quant_min, quant_max)
            else
                quant_range = @sprintf("[%.2f - %.2f)", quant_min, quant_max)
            end
            push!(quant_ranges, quant_range)
        end
        # Build a trace (GenericTrace) + layout, and apply axis range on the layout.
        trace = nothing
        layout = Layout()
        if !isnothing(y_range) && length(y_range) != 2
            @warn "Invalid y_range. Must be either nothing or a vector of length 2."
        end
        if box_plots
            vals = Float64[]
            group_labels = String[]
            for (i, mean_dist) in enumerate(pair_means)
                if !isempty(mean_dist)
                    append!(vals, Float64.(mean_dist))
                    append!(group_labels, fill(quant_ranges[i], length(mean_dist)))
                end
            end
            if horizontal
                trace = box(x=vals, y=group_labels, orientation="h")
            else
                trace = box(x=group_labels, y=vals)
            end
        else
            means = [isempty(dist) ? NaN : mean(dist) for dist in pair_means]
            if horizontal
                trace = bar(x=means, y=quant_ranges, orientation="h")
            else
                trace = bar(x=quant_ranges, y=means, orientation="v")
            end
        end
        if !isnothing(y_range) && length(y_range) == 2
            if horizontal
                layout = Layout(xaxis=attr(range=y_range))
            else
                layout = Layout(yaxis=attr(range=y_range))
            end
        end

        plt = plot(trace, layout)
        if save_plots
            savefig(plt, joinpath(plot_save_dir, "$(sample_name)_region_enrichment_vs_ds_$(n_quantiles)-quantile_average_bar.html"))
        end
        if return_figs
            push!(fig_vec[1], trace)
            push!(fig_vec[2], layout)
        else
            display(plt)
        end
        push!(p_values, KruskalWallisTest(pair_means...))
        push!(means_vecs, pair_means)
    end
    if return_figs
        return fig_vec, p_values, means_vecs
    end
    return p_values
end
"""
    plot_bar_expr(expr_df::DataFrame, gene_list::Vector{Gene}, sample_ind_groups, region_list, global_means, y_range; kwargs...)
Expression analogue of [`plot_bar`](@ref) that aggregates expression
signals across regions and sample groups before plotting. Figures and
summary statistics are optionally returned depending on `return_figs`;
plots can be oriented horizontally or generated as box plots.

If `fold_change_over_mean=true`, values are normalised by the supplied
means (fold-change). If `fold_change_over_mean=false` and
`global_means` contains `SignalDistribution` entries, values are
z-score normalised.

# Arguments
- `expr_df::DataFrame`: DataFrame containing expression data with a `GeneID` column and an `Avg` column for average expression values
- `gene_list::Vector{Gene}`: Genes to include in the plots
- `sample_ind_groups::Vector`: Vector of sample index tuples or vectors for grouping
- `region_list::Vector{GeneRange}`: Regions to aggregate signal over
- `global_means::AbstractVector{<:Union{Float64, SignalDistribution}}`: Mean values (or distributions) for normalization
- `y_range::Union{Nothing, Vector{Int}}`: Y-axis range for plots
- `return_figs::Bool`: If `true`, return plot objects instead of displaying
- `horizontal::Bool`: If `true`, create horizontal bar plots
- `save_plots::Bool`: If `true`, save plots to disk
- `box_plots::Bool`: If `true`, create box plots instead of bar plots
- `n_bins::Int=10`: Number of quantile bins of the grouping variable (fewer if ties make that many impossible)
- `plot_save_dir::String`: Directory to save plots to
"""
function plot_bar_expr(expr_df::DataFrame, 
                  gene_list::Vector{G}, 
                  sample_ind_groups::Vector{T}, 
                  region_list::Vector{GeneRange}, 
                  global_means::Vector{Float64}, 
                  y_range::Union{Nothing, Vector{Int}},
                  return_figs::Bool=false,
                  horizontal::Bool=false,
                  save_plots::Bool=false,
                  box_plots::Bool=true,
                  plot_save_dir::String=".") where {T <: Union{Tuple, Vector{Int}}, G <: Gene}
    return plot_bar_expr(
        expr_df,
        gene_list,
        sample_ind_groups,
        region_list,
        global_means,
        y_range;
        fold_change_over_mean=true,
        return_figs=return_figs,
        horizontal=horizontal,
        save_plots=save_plots,
        box_plots=box_plots,
        plot_save_dir=plot_save_dir,
    )
end

function plot_bar_expr(expr_df::DataFrame, 
                  gene_list::Vector{G}, 
                  sample_ind_groups::Vector{T}, 
                  region_list::Vector{GeneRange}, 
                  global_means::AbstractVector{<:Union{Float64, SignalDistribution}}, 
                  y_range::Union{Nothing, Vector{Int}};
                  fold_change_over_mean::Bool=true,
                  return_figs::Bool=false,
                  horizontal::Bool=false,
                  save_plots::Bool=false,
                  box_plots::Bool=true,
                  plot_save_dir::String=".") where {T <: Union{Tuple, Vector{Int}}, G <: Gene}
    @assert length(region_list) == length(global_means) == length(sample_ind_groups) "length of 'region_list', 'global_means', and 'sample_ind_groups' must be equal."
    fig_vec = return_figs ? [GenericTrace[], Layout[]] : nothing
    p_values = []
    means_vecs = Vector{Vector{Vector{Float64}}}()
    n_quantiles = 10
    gene_expr_quantile_labels = String[]
    gene_expr_quantiles = Int[]
    quantile_legend = String[]
    while n_quantiles > 1
        gene_expr_quantile_labels = cut(expr_df.Avg, n_quantiles)
        if unique(gene_expr_quantile_labels) |> length == n_quantiles
            gene_expr_quantiles = levelcode.(gene_expr_quantile_labels)
            quantile_legend = sortNparsequantrange(string.(unique(gene_expr_quantile_labels)))
            break
        else
            n_quantiles -= 1
        end
    end
    if isempty(gene_expr_quantile_labels)
        println("ERROR: No expression quantiles could be created.")
        return
    end
    n_quantiles = length(unique(gene_expr_quantiles))
    expr_df_quantiles = @pipe copy(expr_df) |> insertcols!(_, :Quantile => gene_expr_quantiles) |> sort(_, :Quantile)
    for (r, sample_inds) in enumerate(sample_ind_groups)
        sample_name = gene_list[1].samples[sample_inds[1]]
        quantile_means = [Vector{Float64}() for i in 1:n_quantiles]
        for d in 1:n_quantiles
            gene_ids = expr_df_quantiles[expr_df_quantiles.Quantile .== d, :GeneID]
            gene_inds = findall([gene.id in gene_ids for gene in gene_list])
            for i in eachindex(gene_inds)
                gene_sigs = [getsiginrange(gene_list[gene_inds[i]], region_list[r], sample_ind) for sample_ind in sample_inds]
                if !any(ismissing.(gene_sigs))
                    pos_count_gene = mean(reduce(vcat, gene_sigs))
                end
                if !any(ismissing.(gene_sigs))
                    push!(quantile_means[d], _apply_plot_normalization(pos_count_gene, fold_change_over_mean, global_means, r))
                else
                    @warn "skipping $(gene_list[gene_inds[i]].id)
                    Does not have data in the specified region for samples $(gene_list[gene_inds[i]].samples[sample_inds])."
                end
            end
        end
        quant_ranges = String[]
        for d in 1:n_quantiles
            gene_inds = findall(gene_expr_quantiles .== d)
            quant_min = minimum(expr_df.Avg[gene_inds])
            quant_max = maximum(expr_df.Avg[gene_inds])
            if d == n_quantiles
                quant_range = @sprintf("[%.2f - %.2f]", quant_min, quant_max)
            else
                quant_range = @sprintf("[%.2f - %.2f)", quant_min, quant_max)
            end
            push!(quant_ranges, quant_range)
        end
        trace = nothing
        layout = Layout()
        if !isnothing(y_range) && length(y_range) != 2
            @warn "Invalid y_range. Must be either nothing or a vector of length 2."
        end
        if box_plots
            vals = Float64[]
            group_labels = String[]
            for (i, mean_dist) in enumerate(quantile_means)
                if !isempty(mean_dist)
                    append!(vals, Float64.(mean_dist))
                    append!(group_labels, fill(quant_ranges[i], length(mean_dist)))
                end
            end
            if horizontal
                trace = box(x=vals, y=group_labels, orientation="h")
            else
                trace = box(x=group_labels, y=vals)
            end
        else
            means = [isempty(dist) ? NaN : mean(dist) for dist in quantile_means]
            if horizontal
                trace = bar(x=means, y=quant_ranges, orientation="h")
            else
                trace = bar(x=quant_ranges, y=means, orientation="v")
            end
        end
        if !isnothing(y_range) && length(y_range) == 2
            if horizontal
                layout = Layout(xaxis=attr(range=y_range))
            else
                layout = Layout(yaxis=attr(range=y_range))
            end
        end

        plt = plot(trace, layout)
        if save_plots
            savefig(plt, joinpath(plot_save_dir, "$(sample_name)_average_enrichment_vs_expr_$(n_quantiles)-quantile_bar.html"))
        end
        if return_figs
            push!(fig_vec[1], trace)
            push!(fig_vec[2], layout)
        else
            display(plt)
        end
        push!(p_values, KruskalWallisTest(quantile_means...))
        push!(means_vecs, quantile_means)
    end
    if return_figs
        return fig_vec, p_values, means_vecs
    end
    return p_values, means_vecs
end
"""
    bootstrapavgenrich(gene_list::Vector{<:Feature}, sample_ind::Int, sample_size::Int, n_bootstraps::Int; upstream_lim::Int=1999, downstream_lim::Int=2000)
Perform bootstrap resampling to estimate average enrichment across a
specified region (controlled by `upstream_lim`/`downstream_lim`) for a
single sample index. Returns the matrix of sampled counts for further
analysis.
"""
function bootstrapavgenrich(gene_list::Vector{F}, sample_ind::Int, sample_size::Int, n_bootstraps::Int; upstream_lim::Int=1999, downstream_lim::Int=2000) where F <: Feature
    region_length = length(-upstream_lim:downstream_lim)
    bootstrap_mat = zeros(region_length, n_bootstraps)
    for i in 1:n_bootstraps
        bootstrap_mat[:,i] = getavgenrich(gene_list[rand(1:length(gene_list), sample_size)], sample_ind, upstream_lim=upstream_lim, downstream_lim=downstream_lim)
    end
    return bootstrap_mat
end
"""
    getpval(test_group::Matrix{Int}, theta0_mat::Matrix{Float64}; adjust_p_value::Bool=true, p_val_mag::Bool=false)
Compute p-values comparing observed counts in `test_group` against the
null distribution encoded by `theta0_mat`. Optional keywords enable
multiple-testing adjustment and returning the magnitude of enrichment.
"""
function getpval(test_group::Matrix{Int}, theta0_mat::Matrix{Float64}; adjust_p_value::Bool=true, p_val_mag::Bool=false) 
    p_vals = Float64[]
    if p_val_mag
        signs = Float64[]
        for i in 1:size(test_group)[1]
            test_result = ChisqTest(test_group[i,:], theta0_mat[i,:])
            push!(signs, sign(test_result.thetahat[1] - test_result.theta0[1]))
            temp_p_val = pvalue(test_result)
            push!(p_vals, temp_p_val)
        end
        if adjust_p_value
            p_vals = MultipleTesting.adjust(p_vals, BenjaminiHochberg())
        end
        return (1 .- p_vals) .* signs
    else
        for i in 1:size(test_group)[1]
            temp_p_val = pvalue(ChisqTest(test_group[i,:], theta0_mat[i,:]))
            push!(p_vals, temp_p_val)
        end
        if adjust_p_value
            p_vals = MultipleTesting.adjust(p_vals, BenjaminiHochberg())
        end
        return p_vals
    end
end
"""
    p_val_enrich(feat_list::Vector{<:Feature}, null_list::Vector{<:Feature}, sample_inds; four_regions::Bool=false, region_lims=[1:1500, 1501:2100, 2101:2600, 2601:4000])
Compute enrichment p-values by comparing feature counts in
`feat_list` against null expectations derived from `null_list`. When
`four_regions` is `true`, counts are averaged over the segments defined
in `region_lims` before testing.
"""
function p_val_enrich(feat_list::Vector{F}, null_list::Vector{G}, sample_inds::Union{Int, Vector{Int}};
                        four_regions::Bool=false, 
                        region_lims::Vector{R}=[1:1500,(1501:2100),(2101:2600),(2601:4000)]) where {F <: Feature, G <: Feature, R <: UnitRange}
    # Average the count across replicates/related samples:
    enrich_counts = Int.(round.(mean([getcountenrich(feat_list, i) for i in [sample_inds...]])))
    theta0 = mean([getavgenrich(null_list, i) for i in [sample_inds...]]) # theta0
    if four_regions
        enrich_counts_1 = Int.(round.(map(v -> mean(v), [enrich_counts[first(lim):last(lim),1] for lim in region_lims])))
        enrich_counts_2 = Int.(round.(map(v -> mean(v), [enrich_counts[first(lim):last(lim),2] for lim in region_lims])))
        enrich_counts = [enrich_counts_1 enrich_counts_2]
        theta0 = map(v -> mean(v), [theta0[first(lim):last(lim)] for lim in region_lims])
    end
    theta0 = [theta0 (1 .- theta0)]
    # return (enrich_counts, theta0) # TODO: REMOVE
    p_val_mat = getpval(enrich_counts, theta0)
    return p_val_mat
end
"""
    averagecoveragebin(feature_list::Vector{<:Feature}, sample_ind::Int; region_cov::Bool=false)
Compute the average binned peak coverage across `feature_list` for the
given `sample_ind`. When `region_cov` is `true`, per-region coverage is
returned instead (currently unimplemented).
"""
function averagecoveragebin(feature_list::Vector{F}, sample_ind::Int; region_cov::Bool=false) where {F<:Feature}
    feature_cov_avg = zeros(length(feature_list))
    if region_cov
        # TODO
        error("under construction")
    else
        for (i, feature) in enumerate(feature_list)
            temp_avg = sum(feature.binsignals[sample_ind]) / length(feature.binsignals[sample_ind])
            feature_cov_avg[i] = temp_avg
        end
    end
    return feature_cov_avg
end
"""
    symmetricenrich(repeat_list::Vector{Repeat}, signal_ind::Int; peak_data::Bool=true, region_length::Int=1000)
    symmetricenrich(gene_list::Vector{Gene}, signal_ind::Int; peak_data::Bool=true, region_length::Int=1000)
Aggregate symmetric enrichment profiles around repeats or genes for the
specified `signal_ind`. The region surrounding each element is sampled
with length `region_length`, and either peak or continuous signal can be
used depending on `peak_data`.
"""
function symmetricenrich(repeat_list::Vector{Repeat}, signal_ind::Int; peak_data::Bool=true, region_length::Int=1000)
    if isodd(region_length)
        upstream_limit = Int(floor(region_length/2))
        downstream_limit = upstream_limit
    else
        upstream_limit = Int(region_length/2)
        downstream_limit = upstream_limit - 1
    end
    n_counted = 0
    enrich_vec = zeros(region_length)
    for repeat_elem in repeat_list
        repeat_length = repeat_elem.repeat_end - repeat_elem.repeat_start
        if repeat_length >= region_length
            if isodd(repeat_length)
                center_coord = Int(ceil(repeat_length/2))
            else
                center_coord = Int(repeat_length/2)
            end
            downstream_limit_temp = center_coord + downstream_limit
            upstream_limit_temp = (center_coord - upstream_limit)
            signal_range = upstream_limit_temp:downstream_limit_temp
            forward_signal = repeat_elem.binsignals[signal_ind][signal_range]
            reverse_signal = reverse(forward_signal)
            average_signal = (forward_signal .+ reverse_signal) ./ 2
            enrich_vec .+= average_signal
            n_counted += 1
        end
    end
    return (enrich_vec ./ n_counted, n_counted)
end
function symmetricenrich(gene_list::Vector{Gene}, signal_ind::Int; peak_data::Bool=true, region_length::Int=1000)
    if isodd(region_length)
        upstream_limit = Int(floor(region_length/2))
        downstream_limit = upstream_limit
    else
        downstream_limit = Int(region_length/2)
        upstream_limit = downstream_limit - 1
    end
    n_counted = 0
    enrich_vec = zeros(region_length)
    for gene in gene_list
        gene_length = gene.gene_end - gene.gene_start
        if gene_length >= region_length
            if isodd(gene_length)
                center_coord = Int(ceil(gene_length/2))
            else
                center_coord = Int(gene_length/2)
            end
            downstream_limit_temp = center_coord + downstream_limit
            upstream_limit_temp = (center_coord - upstream_limit)
            signal_range = upstream_limit_temp:downstream_limit_temp
            forward_signal = gene.binsignals[signal_ind][signal_range]
            reverse_signal = reverse(forward_signal)
            average_signal = (forward_signal .+ reverse_signal) ./ 2
            enrich_vec .+= average_signal
            n_counted += 1
        end
    end
    return (enrich_vec ./ n_counted, n_counted)
end
"""
    intergenic_dist(ref_genome)
Compute the distribution of intergenic distances across all scaffolds
within `ref_genome`, returning a tuple of distances and associated gene
pairs.
"""
function intergenic_dist(ref_genome)
    error("under construction")
end
"""
    perm_cor_2side(X::Vector{Float64}, Y::Vector{Float64}, N::Int=10000)
Perform a two-sided permutation test for correlation between `X` and
`Y`, using `N` random permutations to estimate the null distribution.
Returns the observed correlation and permutation-based p-value.
"""
function perm_cor_2side(X::Vector{Float64}, Y::Vector{Float64})
    N = 0
    @assert length(X) == length(Y) "Vectors X and Y must be the same length."
    original_cor = cor(X, Y)
    Yperm = copy(Y)
    perm_cors = Float64[]

    if length(X) <= 9
        N = factorial(length(X)) - 1
        y_perms = collect(permutations(Y))
        for perm in y_perms
            push!(perm_cors, abs(cor(X, collect(perm))))
        end
    else
        N = factorial(9) - 1
        already_added = Set{Vector{Float64}}()
        iters = 0
        while length(perm_cors) < N && iters < N * 2
            shuffle!(Yperm)
            iters += 1
            if Yperm in already_added
                continue
            end
            push!(perm_cors, abs(cor(X, Yperm)))
        end
    end
    
    return (
        (count(c -> c >= abs(original_cor), perm_cors) + 1) / (N + 1),
        original_cor
    )
end
"""
    get_cor(paralog_df::DataFrame, gene_range::GeneRange, sample_inds::Vector{Int}, genome::RefGenome, global_mean::Float64)
Compute the permutation-based correlation between enrichment values
within `gene_range` and synonymous substitution rates (`dS`) for gene
pairs listed in `paralog_df`. Averaged enrichment across `sample_inds`
is compared against `global_mean` before correlation testing.
"""
function get_cor(paralog_df::DataFrame, 
                 gene_range::GeneRange, 
                 sample_inds::Vector{Int}, 
                 genome::RefGenome, 
                 global_mean::Float64)
    XS = []
    YS = []
    for sample_ind in sample_inds
        genes = GenomeTypes.get(genome, collect(paralog_df.GeneID))
        paralogs = GenomeTypes.get(genome, collect(paralog_df.ParalogID))
        enrich_vals_gene = [!siginrange(gene, gene_range) ? missing : mean(getsiginrange(gene, gene_range, sample_ind)) for gene in genes]
        enrich_vals_paralog = [!siginrange(paralog, gene_range) ? missing : mean(getsiginrange(paralog, gene_range, sample_ind)) for paralog in paralogs]
        enrich_means = [(!ismissing(pair[1]) && !ismissing(pair[2])) ? mean(pair) / global_mean : missing for pair in zip(enrich_vals_gene, enrich_vals_paralog)]
        pairs_filtered = [pair for pair in zip(enrich_means, paralog_df.dS) if !ismissing(pair[1]) && !ismissing(pair[2])]
        xs = [pair[1] for pair in pairs_filtered]
        ys = [pair[2] for pair in pairs_filtered]
        push!(XS, xs)
        push!(YS, ys)
    end
    XS = reduce(hcat, XS)
    YS = reduce(hcat, YS)
    XS = vec(mean(XS, dims=2))
    YS = vec(mean(YS, dims=2))
    return perm_cor_2side(XS, YS)
end
"""
    get_cor_expr(expr_df::DataFrame, gene_range::GeneRange, sample_inds::Vector{Int}, genome::RefGenome, global_mean::Float64)
Calculate the correlation between expression-derived enrichment in
`gene_range` and the `dS` values recorded in `expr_df`. Enrichment is
averaged across `sample_inds` and normalised by `global_mean` before
permutation testing.
"""
function get_cor_expr(expr_df::DataFrame, 
                      gene_range::GeneRange, 
                      sample_inds::Vector{Int}, 
                      genome::RefGenome)
    XS = []
    YS = []
    for sample_ind in sample_inds
        genes = GenomeTypes.get(genome, collect(expr_df.GeneID))
        xs = [getsiginrange(gene, gene_range, sample_ind) for gene in genes]
        ys = [expr_df.Avg[i] for (i, gene_sig) in enumerate(xs) if !ismissing(gene_sig)]
        push!(XS, mean.(collect(skipmissing(xs))))
        push!(YS, ys)
    end
    XS = reduce(hcat, XS)
    YS = reduce(hcat, YS)
    XS = vec(mean(XS, dims=2))
    YS = vec(mean(YS, dims=2))
    return perm_cor_2side(XS, YS)
end
export parse_quantile,
       sortNparsequantrange,
       getrange,
       getsiginrange,
       siginrange,
       to_percent,
       findcombinations,
       combination_prop,
       plot_enrich_region,
       plot_enrich_percent,
       plot_enrich_expr_region,
       plot_enrich_expr_percent,
       plot_bar,
       plot_bar_expr,
       bootstrapavgenrich,
       getpval,
       p_val_enrich,
       averagecoveragebin,
       symmetricenrich,
       intergenic_dist,
       perm_cor_2side,
       get_cor,
       get_cor_expr,
       η²
end # module
