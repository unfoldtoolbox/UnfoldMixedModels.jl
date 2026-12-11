using UnfoldSim, Test
@testset "rePCA" begin
    data, evts = UnfoldSim.predef_eeg(10; n_items = 20, sfreq = 10, return_epoched = true)

    data = reshape(data, 1, size(data, 1), :)
    evts[!, :y] = data[1, 1, :]

    times = range(0, 1, size(data, 2))

    f0 = @formula 0 ~ 1 + condition + (1 | item) + (1 + continuous | subject)
    f_MM = @formula y ~ 1 + condition + (1 | item) + (1 + continuous | subject)

    m = fit(UnfoldModel, [Any => (f0, times)], evts, data)
    m_MM = fit(LinearMixedModel, f_MM, evts)
    repca_results = MixedModels.rePCA(data, m)

    repca_lmm = MixedModels.rePCA(m_MM)

    @test repca_results.subject[:, 1] ≈ repca_lmm.subject
    @test repca_results.item[:, 1] ≈ repca_lmm.item



end
@testset "LMM LRT" begin
    data, evts = UnfoldSim.predef_eeg(10; n_items = 20, sfreq = 10, return_epoched = true)
    subj_idx = [parse(Int, split(string(s), 'S')[2]) for s in evts.subject]
    evts.latency .+= size(data, 1) .* (subj_idx .- 1)

    data = reshape(data, 1, size(data, 1), size(data, 2) * size(data, 3)) # add second channel
    data = vcat(data, data)

    times = range(0, 1, size(data, 2))

    f0 = @formula 0 ~ 1 + condition + (1 | subject)
    f1 = @formula 0 ~ 1 + condition + continuous + (1 | subject)

    m0 = fit(UnfoldModel, [Any => (f0, times)], evts, data)
    m1 = fit(UnfoldModel, [Any => (f1, times)], evts, data)

    uf_lrt = likelihoodratiotest(data, m0, m1)
    uf_pval = reshape(vcat(pvalue(uf_lrt)...), size(data, 2), 2)'
    @test uf_pval[1, :] == uf_pval[2, :]

    #---
    # 2D input (time x trial): fake_lmm must pick the correct timepoint per fit
    # (regression: all fake models previously used timepoint 1, giving NaN p-values)
    data2d = data[1, :, :]
    m0_2d = fit(UnfoldModel, [Any => (f0, times)], evts, data2d)
    m1_2d = fit(UnfoldModel, [Any => (f1, times)], evts, data2d)
    uf_lrt_2d = likelihoodratiotest(data2d, m0_2d, m1_2d)
    pvals_2d = vcat(pvalue(uf_lrt_2d)...)
    @test !any(isnan, pvals_2d)
    @test isapprox(pvals_2d, uf_pval[1, :]; atol = 1e-10)

    #---
    for tix = 1:3
        evts[!, :y] = data[1, tix, :]

        f0 = @formula y ~ 1 + condition + (1 | subject)
        f1 = @formula y ~ 1 + condition + continuous + (1 | subject)

        lmm0 = fit(MixedModel, f0, evts)
        lmm1 = fit(MixedModel, f1, evts)




        mm_lrt = MixedModels.likelihoodratiotest(lmm0, lmm1)
        #---
        @test isapprox(last(mm_lrt.pvalues), uf_pval[1, tix]; atol = 1e-10) # MM5 prepends a NaN for the null model
        #---
    end

end
