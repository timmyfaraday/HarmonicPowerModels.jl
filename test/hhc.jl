################################################################################
# HarmonicPowerModels.jl                                                       #
# Extension package of PowerModels.jl for Steady-State Power System            #
# Optimization with Power Harmonics.                                           #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker, Hakan Ergun                                          #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - reviewed TVA                                                        #
################################################################################

@testset "Harmonic Hosting Capacity" begin

    @testset "NLP - Industrial Network" begin
        # read-in data 
        path = joinpath(HPM.BASE_DIR,"test/data/matpower/industrial_network_hhc.m")
        data = HPM.parse_file(path)
        # no zero-sequence line or generator data: the IV models use the positive-sequence data at the triplen harmonics
        data["zero_sequence_fallback"] = true

        # set the formulation
        form = dHHC_NLP

        # define the set of considered harmonics
        H   = [1, 3, 5, 7, 9, 13]
        H⁰  = H[(H.%3).==0]

        # build harmonic data
        hdata = HPM.replicate(data, H=H)

        # solve HHC problem
        results_hhc = HPM.solve_hhc(hdata, form, solver_nlp)

        @testset "Feasibility and Objective" begin
            # solved to optimality
            @test results_hhc["termination_status"] == LOCALLY_SOLVED
            # objective value depending on fairness principle
            if hdata["principle"] == "maximum efficiency"
                @test isapprox(results_hhc["objective"], 0.165255; atol = 1e-4)
            elseif hdata["principle"] == "absolute equality"
                @test isapprox(results_hhc["objective"], 0.019055; atol = 1e-4)
            end
        end

        @testset "Root Mean Square Voltage" begin 
            # Uminᵢ ≤ RMSᵢ = √(∑ₕ(|Uᵢₕ|²)) ≤ Umaxᵢ, ∀ i ∈ I
            for (nb, bus) ∈ data["bus"]
                vmin    = bus["vmin"]
                vmax    = bus["vmax"]
                
                vm      = [results_hhc["solution"]["nw"]["$nh"]["bus"][nb]["vm"] 
                                for nh ∈ H]

                @test vmin ⪅ sqrt(sum(vm.^2))
                @test sqrt(sum(vm.^2)) ⪅ vmax
            end
        end
        
        @testset "Total Harmonic Voltage Distortion" begin
            # THDᵢ = √(∑ₕ(|Uᵢₕ|²) / |Uᵢ₁|²) ≤ THDmaxᵢ, ∀ i ∈ I
            for (nb,bus) ∈ data["bus"]
                thdmax  = bus["thdmax"]

                vm_fund = results_hhc["solution"]["nw"]["1"]["bus"][nb]["vm"]
                vm_harm = [results_hhc["solution"]["nw"]["$nh"]["bus"][nb]["vm"] 
                                for nh ∈ H if nh ≠ 1]

                @test sqrt(sum(vm_harm.^2) / vm_fund^2) ⪅ thdmax
            end
        end
        
        @testset "Individual Harmonic Voltage Distortion" begin
            # IHDᵢₕ = √(|Uᵢₕ|² / |Uᵢ₁|²) ≤ IHDmaxᵢₕ, ∀ i ∈ I, h ∈ H
            for nh ∈ H, (nb,bus) in hdata["nw"]["$nh"]["bus"] if nh ≠ 1
                ihdmax  = bus["ihdmax"]

                vm_fund = results_hhc["solution"]["nw"]["1"]["bus"][nb]["vm"]
                vm_harm = results_hhc["solution"]["nw"]["$nh"]["bus"][nb]["vm"]

                @test sqrt(vm_harm^2 / vm_fund^2) ⪅ ihdmax
            end end
        end

        @testset "Branch Currents" begin
            for nh ∈ H, (nb, branch) in hdata["nw"]["$nh"]["branch"]
                f_bus   = branch["f_bus"]
                t_bus   = branch["t_bus"]

                y_fr    = branch["g_fr"] + im * branch["b_fr"]
                y_to    = branch["g_to"] + im * branch["b_to"]

                z       = branch["br_r"] + im * branch["br_x"]

                v_fr    = results_hhc["solution"]["nw"]["$nh"]["bus"]["$f_bus"]["vr"] +
                          results_hhc["solution"]["nw"]["$nh"]["bus"]["$f_bus"]["vi"] * im
                v_to    = results_hhc["solution"]["nw"]["$nh"]["bus"]["$t_bus"]["vr"] + 
                          results_hhc["solution"]["nw"]["$nh"]["bus"]["$t_bus"]["vi"] * im
                
                cs      = results_hhc["solution"]["nw"]["$nh"]["branch"]["$nb"]["csr_fr"] +
                          results_hhc["solution"]["nw"]["$nh"]["branch"]["$nb"]["csi_fr"] * im
                c_fr    = results_hhc["solution"]["nw"]["$nh"]["branch"]["$nb"]["cr_fr"] + 
                          results_hhc["solution"]["nw"]["$nh"]["branch"]["$nb"]["ci_fr"] * im
                c_to    = results_hhc["solution"]["nw"]["$nh"]["branch"]["$nb"]["cr_to"] +
                          results_hhc["solution"]["nw"]["$nh"]["branch"]["$nb"]["ci_to"] * im

                # branch total current 
                # Īᵦᵢⱼₕ = Ūᵢ * yˢʰᵦᵢⱼₕ ± Īˢᵦᵢⱼₕ, ∀ βij in Tᵇ, h in H
                @test c_fr ≈ v_fr * y_fr + cs
                @test c_to ≈ v_to * y_to - cs
                # Ohm's law 
                # Īˢᵦᵢⱼₕ = (Ūᵢₕ - Ūⱼₕ) * zᵦ, ∀ βij in Tᵇ⁻ᶠʳ, h in H
                @test v_fr - v_to ≈ z * cs
            end
        end

        @testset "Transformer Voltages and Currents" begin
            for nh ∈ H, (nx, xfmr) in hdata["nw"]["$nh"]["xfmr"]
                f_bus   = xfmr["f_bus"]
                t_bus   = xfmr["t_bus"]

                vg      = parse(Int, xfmr["vg"][3:end])

                cnf1    = xfmr["cnf1"]
                cnf2    = xfmr["cnf2"]

                gnd1    = xfmr["gnd1"]
                gnd2    = xfmr["gnd2"]

                t_vg    = xfmr["tr"] + im * xfmr["ti"]

                u_fr    = results_hhc["solution"]["nw"]["$nh"]["bus"]["$f_bus"]["vr"] +
                          results_hhc["solution"]["nw"]["$nh"]["bus"]["$f_bus"]["vi"] * im
                u_to    = results_hhc["solution"]["nw"]["$nh"]["bus"]["$t_bus"]["vr"] + 
                          results_hhc["solution"]["nw"]["$nh"]["bus"]["$t_bus"]["vi"] * im

                gsh     = xfmr["gsh"]
                z       = xfmr["xsc"] * im

                r_fr    = xfmr["r1"]
                z0_fr   = xfmr["re1"] +
                          xfmr["xe1"] * im
                ysh_fr  = ifelse(cnf1 == 'D' && nh ∈ H⁰, 1 / xfmr["r1"], 0.0)

                r_to    = xfmr["r2"]
                z0_to   = xfmr["re2"] +
                          xfmr["xe2"] * im
                ysh_to  = ifelse(cnf2 == 'D' && nh ∈ H⁰, 1 / xfmr["r2"], 0.0)

                e       = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["erx"] +
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["eix"] * im
                θe      = angle(e)

                vt_fr   = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["vrx_fr"] +
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["vix_fr"] * im
                vt_to   = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["vrx_to"] +
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["vix_to"] * im
                θv      = angle(vt_to)

                cmt     = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["cmrx"] +
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["cmix"] * im

                ct_fr   = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["crx_fr"] +
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["cix_fr"] * im
                ct_to   = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["crx_to"] + 
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["cix_to"] * im 

                cst_fr  = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["csrx_fr"] +
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["csix_fr"] * im
                cst_to  = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["csrx_to"] + 
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["csix_to"] * im

                ## Core
                # Kirchhoff's current law
                # tᵛᵍₓₕ * (Iˢₓᵢⱼₕ - Īᵐₓₕ + gˢʰₓₕ * Ēₓₕ) + Iₓⱼᵢₕ = 0, ∀ xij ∈ Tˣ⁻ᶠʳ, h ∈ H 
                @test conj(t_vg) * (cst_fr - cmt - gsh * e) + cst_to ≈ 0.0
                # Ohm's law
                # Vₓᵢⱼₕ - Ēₓₕ = zˢ * Iˢₓᵢⱼₕ
                @test vt_fr - e ≈ z * cst_fr
                # transformer phase shift
                # Eₓₕ = tᵛᵍₓₕ * Vₓⱼᵢₕ, ∀ xji ∈ Tˣ⁻ᵗᵒ, h ∈ H 
                @test e ≈ t_vg * vt_to

                ## Winding
                # Current balance
                # Iˢₓᵢⱼₕ = Iₓᵢⱼₕ + yˢʰₓᵢⱼₕ * Vₓᵢⱼₕ, ∀ xij ∈ Tˣ, h ∈ H
                @test cst_fr ≈ ct_fr + ysh_fr * vt_fr 
                @test cst_to ≈ ct_to + ysh_to * vt_to
                # Ohm's law (pos./neg. seq.)
                # Uᵢₕ - Vₓᵢⱼₕ = rₓᵢⱼₕ Iₓᵢⱼₕ, ∀ xij ∈ Tˣ, h ∈ H⁺∪H⁻ 
                if nh ∉ H⁰ @test u_fr - vt_fr ≈ r_fr * ct_fr end 
                if nh ∉ H⁰ @test u_to - vt_to ≈ r_to * ct_to end
                # Ohm's law (zero seq.)
                # Uᵢₕ - Vₓᵢⱼₕ = (rₓᵢⱼₕ + z⁰ₓᵢⱼₕ) Iₓᵢⱼₕ, ∀ xij ∈ Tˣ⁻ᵉᵃʳᵗʰᵉᵈ, h ∈ H⁰
                if gnd1 == 1 && nh ∈ H⁰ @test u_fr - vt_fr ≈ (r_fr + z0_fr) * ct_fr end
                if gnd2 == 1 && nh ∈ H⁰ @test u_to - vt_to ≈ (r_to + z0_to) * ct_to end
                # Zero-seq. current blocking
                # |I|ₓᵢⱼₕ = 0, ∀ xij ∈ Tˣ⁻ᵈᵉˡᵗᵃ, h ∈ H⁰
                if cnf1 == 'D' && nh ∈ H⁰ @test abs(ct_fr) ≈ 0.0 end
                if cnf2 == 'D' && nh ∈ H⁰ @test abs(ct_to) ≈ 0.0 end
                # |I|ₓᵢⱼₕ = 0, ∀ xij ∈ Tˣ⁻ⁿᵉ, h ∈ H⁰
                # |Iˢ|ₓᵢⱼₕ = 0, ∀ xij ∈ Tˣ⁻ⁿᵉ, h ∈ H⁰
                if cnf1 ≠ 'D' && gnd1 == 0 && nh ∈ H⁰ @test abs(ct_fr) ≈ 0.0 end
                if cnf1 ≠ 'D' && gnd1 == 0 && nh ∈ H⁰ @test abs(cst_fr) ≈ 0.0 end
                if cnf2 ≠ 'D' && gnd2 == 0 && nh ∈ H⁰ @test abs(ct_to) ≈ 0.0 end
                if cnf2 ≠ 'D' && gnd2 == 0 && nh ∈ H⁰ @test abs(cst_to) ≈ 0.0 end
                # The phase shift for the harmonic voltage over a transformer, i.e.,
                # between the excitation Eₓₕ and internal voltage of the second 
                # winding V₂ₕ in a balanced (optimal) power flow should relate as 
                # follows:
                # - 'positive sequence' harmonics, i.e., h = 1 + 3n = 1, 4, 7...
                #       θⱽ - θᵉ ≈ vg * π/6
                # - 'negative sequence' harmonics, i.e., h = 2 + 3n = 2, 5, 8...
                #       θⱽ - θᵉ ≈ -vg * π/6
                # - 'zero sequence' harmonics, i.e., h = 3 + 3n = 3, 6, 9...
                #       θⱽ ≈ θᵉ
                if HPM.is_pos_sequence(nh)
                    Δθ = ceil(abs(θv - θe - vg * π/6), digits=10)
                elseif HPM.is_neg_sequence(nh)
                    Δθ = ceil(abs(θv - θe + vg * π/6), digits=10)
                elseif HPM.is_zero_sequence(nh)
                    Δθ = ceil(abs(θv - θe), digits=10)
                end
                @test e ≈ 0.0 || Δθ % 2pi ≈ 0.0
            end
        end
    end

    @testset "SOC - Industrial Network" begin
        # read-in data 
        path = joinpath(HPM.BASE_DIR,"test/data/matpower/industrial_network_hhc.m")
        data = HPM.parse_file(path)
        # no zero-sequence line or generator data: the IV models use the positive-sequence data at the triplen harmonics
        data["zero_sequence_fallback"] = true

        # set the formulation
        form = dHHC_SOC

        # define the set of considered harmonics
        H   = [1, 3, 5, 7, 9, 13]
        H⁰  = H[(H.%3).==0]

        # build harmonic data
        hdata = HPM.replicate(data, H=H)
        for (n, nw) in hdata["nw"]
            for (b, bus) in nw["bus"]
                bus["angle_range"] = 0.0
            end
        end

        # solve HHC problem
        results_hhc = HPM.solve_hhc(hdata, form, solver_soc, solver_nlp)

        @testset "Feasibility and Objective" begin
            # solved to optimality
            @test results_hhc["termination_status"] == OPTIMAL
            # objective value depending on fairness principle
            if hdata["principle"] == "maximum efficiency"
                @test isapprox(results_hhc["objective"], 0.165255; atol = 1e-4)
            elseif hdata["principle"] == "absolute equality"
                @test isapprox(results_hhc["objective"], 0.019055; atol = 1e-4)
            end
        end

        @testset "Root Mean Square" begin 
            # Uminᵢ ≤ RMSᵢ = √(∑ₕ(|Uᵢₕ|²)) ≤ Umaxᵢ, ∀ i ∈ I
            for (nb, bus) ∈ data["bus"]
                vmin    = bus["vmin"]
                vmax    = bus["vmax"]
                
                vm      = vcat( hdata["nw"]["1"]["bus"][nb]["vm"], 
                                [results_hhc["solution"]["nw"]["$nh"]["bus"][nb]["vm"] 
                                    for nh ∈ H if nh ≠ 1])

                @test vmin ⪅ sqrt(sum(vm.^2))
                @test sqrt(sum(vm.^2)) ⪅ vmax
            end
        end

        @testset "Total Harmonic Distortion" begin
            # THDᵢ = √(∑ₕ(|Uᵢₕ|²) / |Uᵢ₁|²) ≤ THDmaxᵢ, ∀ i ∈ I
            for (nb,bus) ∈ data["bus"]
                thdmax  = bus["thdmax"]

                vm_fund = hdata["nw"]["1"]["bus"][nb]["vm"]
                vm_harm = [results_hhc["solution"]["nw"]["$nh"]["bus"][nb]["vm"] 
                                for nh ∈ H if nh ≠ 1]

                @test sqrt(sum(vm_harm.^2) / vm_fund^2) ⪅ thdmax
            end
        end

        @testset "Individual Harmonic Distortion" begin
            # IHDᵢₕ = √(|Uᵢₕ|² / |Uᵢ₁|²) ≤ IHDmaxᵢₕ, ∀ i ∈ I, h ∈ H / 1
            for nh ∈ setdiff(H,1), (nb,bus) in hdata["nw"]["$nh"]["bus"]
                ihdmax  = bus["ihdmax"]

                vm_fund = hdata["nw"]["1"]["bus"][nb]["vm"]
                vm_harm = results_hhc["solution"]["nw"]["$nh"]["bus"][nb]["vm"]

                @test sqrt(vm_harm^2 / vm_fund^2) ⪅ ihdmax
            end
        end

        @testset "Branch Currents" begin
            for nh ∈ H, (nb, branch) in hdata["nw"]["$nh"]["branch"] if nh ≠ 1
                f_bus   = branch["f_bus"]
                t_bus   = branch["t_bus"]

                y_fr    = branch["g_fr"] + im * branch["b_fr"]
                y_to    = branch["g_to"] + im * branch["b_to"]

                z       = branch["br_r"] + im * branch["br_x"]

                v_fr    = results_hhc["solution"]["nw"]["$nh"]["bus"]["$f_bus"]["vr"] +
                          results_hhc["solution"]["nw"]["$nh"]["bus"]["$f_bus"]["vi"] * im
                v_to    = results_hhc["solution"]["nw"]["$nh"]["bus"]["$t_bus"]["vr"] + 
                          results_hhc["solution"]["nw"]["$nh"]["bus"]["$t_bus"]["vi"] * im
                
                cs      = results_hhc["solution"]["nw"]["$nh"]["branch"]["$nb"]["csr_fr"] +
                          results_hhc["solution"]["nw"]["$nh"]["branch"]["$nb"]["csi_fr"] * im
                c_fr    = results_hhc["solution"]["nw"]["$nh"]["branch"]["$nb"]["cr_fr"] + 
                          results_hhc["solution"]["nw"]["$nh"]["branch"]["$nb"]["ci_fr"] * im
                c_to    = results_hhc["solution"]["nw"]["$nh"]["branch"]["$nb"]["cr_to"] +
                          results_hhc["solution"]["nw"]["$nh"]["branch"]["$nb"]["ci_to"] * im

                # branch total current 
                # Īᵦᵢⱼₕ = Ūᵢ * yˢʰᵦᵢⱼₕ ± Īˢᵦᵢⱼₕ, ∀ βij in Tᵇ, h in H
                @test c_fr ≈ v_fr * y_fr + cs
                @test c_to ≈ v_to * y_to - cs
                # Ohm's law 
                # Īˢᵦᵢⱼₕ = (Ūᵢₕ - Ūⱼₕ) * zᵦ, ∀ βij in Tᵇ⁻ᶠʳ, h in H
                @test v_fr - v_to ≈ z * cs
            end end
        end

        @testset "Transformer Voltages and Currents" begin
            for nh ∈ H, (nx, xfmr) in hdata["nw"]["$nh"]["xfmr"] if nh ≠ 1
                f_bus   = xfmr["f_bus"]
                t_bus   = xfmr["t_bus"]

                vg      = parse(Int, xfmr["vg"][3:end])

                cnf1    = xfmr["cnf1"]
                cnf2    = xfmr["cnf2"]

                gnd1    = xfmr["gnd1"]
                gnd2    = xfmr["gnd2"]

                t_vg    = xfmr["tr"] + im * xfmr["ti"]

                u_fr    = results_hhc["solution"]["nw"]["$nh"]["bus"]["$f_bus"]["vr"] +
                          results_hhc["solution"]["nw"]["$nh"]["bus"]["$f_bus"]["vi"] * im
                u_to    = results_hhc["solution"]["nw"]["$nh"]["bus"]["$t_bus"]["vr"] + 
                          results_hhc["solution"]["nw"]["$nh"]["bus"]["$t_bus"]["vi"] * im

                gsh     = xfmr["gsh"]
                z       = xfmr["xsc"] * im

                r_fr    = xfmr["r1"]
                z0_fr   = xfmr["re1"] +
                          xfmr["xe1"] * im
                ysh_fr  = ifelse(cnf1 == 'D' && nh ∈ H⁰, 1 / xfmr["r1"], 0.0)

                r_to    = xfmr["r2"]
                z0_to   = xfmr["re2"] +
                          xfmr["xe2"] * im
                ysh_to  = ifelse(cnf2 == 'D' && nh ∈ H⁰, 1 / xfmr["r2"], 0.0)

                e       = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["erx"] +
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["eix"] * im
                θe      = angle(e)

                vt_fr   = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["vrx_fr"] +
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["vix_fr"] * im
                vt_to   = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["vrx_to"] +
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["vix_to"] * im
                θv      = angle(vt_to)

                cmt     = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["cmrx"] +
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["cmix"] * im

                ct_fr   = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["crx_fr"] +
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["cix_fr"] * im
                ct_to   = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["crx_to"] + 
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["cix_to"] * im 

                cst_fr  = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["csrx_fr"] +
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["csix_fr"] * im
                cst_to  = results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["csrx_to"] + 
                          results_hhc["solution"]["nw"]["$nh"]["xfmr"]["$nx"]["csix_to"] * im

                ## Core
                # Kirchhoff's current law
                # tᵛᵍₓₕ * (Iˢₓᵢⱼₕ - Īᵐₓₕ + gˢʰₓₕ * Ēₓₕ) + Iₓⱼᵢₕ = 0, ∀ xij ∈ Tˣ⁻ᶠʳ, h ∈ H 
                @test conj(t_vg) * (cst_fr - cmt - gsh * e) + cst_to ≈ 0.0
                # Ohm's law
                # Vₓᵢⱼₕ - Ēₓₕ = zˢ * Iˢₓᵢⱼₕ
                @test vt_fr - e ≈ z * cst_fr
                # transformer phase shift
                # Eₓₕ = tᵛᵍₓₕ * Vₓⱼᵢₕ, ∀ xji ∈ Tˣ⁻ᵗᵒ, h ∈ H 
                @test e ≈ t_vg * vt_to

                ## Winding
                # Current balance
                # Iˢₓᵢⱼₕ = Iₓᵢⱼₕ + yˢʰₓᵢⱼₕ * Vₓᵢⱼₕ, ∀ xij ∈ Tˣ, h ∈ H
                @test cst_fr ≈ ct_fr + ysh_fr * vt_fr 
                @test cst_to ≈ ct_to + ysh_to * vt_to
                # Ohm's law (pos./neg. seq.)
                # Uᵢₕ - Vₓᵢⱼₕ = rₓᵢⱼₕ Iₓᵢⱼₕ, ∀ xij ∈ Tˣ, h ∈ H⁺∪H⁻ 
                if nh ∉ H⁰ @test u_fr - vt_fr ≈ r_fr * ct_fr end 
                if nh ∉ H⁰ @test u_to - vt_to ≈ r_to * ct_to end
                # Ohm's law (zero seq.)
                # Uᵢₕ - Vₓᵢⱼₕ = (rₓᵢⱼₕ + z⁰ₓᵢⱼₕ) Iₓᵢⱼₕ, ∀ xij ∈ Tˣ⁻ᵉᵃʳᵗʰᵉᵈ, h ∈ H⁰
                if gnd1 == 1 && nh ∈ H⁰ @test u_fr - vt_fr ≈ (r_fr + z0_fr) * ct_fr end
                if gnd2 == 1 && nh ∈ H⁰ @test u_to - vt_to ≈ (r_to + z0_to) * ct_to end
                # Zero-seq. current blocking
                # |I|ₓᵢⱼₕ = 0, ∀ xij ∈ Tˣ⁻ᵈᵉˡᵗᵃ, h ∈ H⁰
                if cnf1 == 'D' && nh ∈ H⁰ @test abs(ct_fr) ≈ 0.0 end
                if cnf2 == 'D' && nh ∈ H⁰ @test abs(ct_to) ≈ 0.0 end
                # |I|ₓᵢⱼₕ = 0, ∀ xij ∈ Tˣ⁻ⁿᵉ, h ∈ H⁰
                # |Iˢ|ₓᵢⱼₕ = 0, ∀ xij ∈ Tˣ⁻ⁿᵉ, h ∈ H⁰
                if cnf1 ≠ 'D' && gnd1 == 0 && nh ∈ H⁰ @test abs(ct_fr) ≈ 0.0 end
                if cnf1 ≠ 'D' && gnd1 == 0 && nh ∈ H⁰ @test abs(cst_fr) ≈ 0.0 end
                if cnf2 ≠ 'D' && gnd2 == 0 && nh ∈ H⁰ @test abs(ct_to) ≈ 0.0 end
                if cnf2 ≠ 'D' && gnd2 == 0 && nh ∈ H⁰ @test abs(cst_to) ≈ 0.0 end
                # The phase shift for the harmonic voltage over a transformer, i.e.,
                # between the excitation Eₓₕ and internal voltage of the second 
                # winding V₂ₕ in a balanced (optimal) power flow should relate as 
                # follows:
                # - 'positive sequence' harmonics, i.e., h = 1 + 3n = 1, 4, 7...
                #       θⱽ - θᵉ ≈ vg * π/6
                # - 'negative sequence' harmonics, i.e., h = 2 + 3n = 2, 5, 8...
                #       θⱽ - θᵉ ≈ -vg * π/6
                # - 'zero sequence' harmonics, i.e., h = 3 + 3n = 3, 6, 9...
                #       θⱽ ≈ θᵉ
                if HPM.is_pos_sequence(nh)
                    Δθ = ceil(abs(θv - θe - vg * π/6), digits=10)
                elseif HPM.is_neg_sequence(nh)
                    Δθ = ceil(abs(θv - θe + vg * π/6), digits=10)
                elseif HPM.is_zero_sequence(nh)
                    Δθ = ceil(abs(θv - θe), digits=10)
                end
                @test e ≈ 0.0 || Δθ % 2pi ≈ 0.0
            end end
        end
    end

    @testset "Equivalence NLP vs SOC - Industrial Network" begin
        # read-in data 
        path = joinpath(HPM.BASE_DIR,"test/data/matpower/industrial_network_hhc.m")
        data = HPM.parse_file(path)
        # no zero-sequence line or generator data: the IV models use the positive-sequence data at the triplen harmonics
        data["zero_sequence_fallback"] = true

        # set the formulation
        form_nlp = dHHC_NLP
        form_soc = dHHC_SOC

        # define the set of considered harmonics
        H=[1, 3, 5, 7, 9, 13]

        # build harmonic data
        hdata = HPM.replicate(data, H=H)
        for (n, nw) in hdata["nw"]
            for (b, bus) in nw["bus"]
                bus["angle_range"] = 0.0
            end
        end
        # the joint NLP solves the fundamental in the model and cannot apply the
        # local angle reference, so compare both in the (deprecated) network frame
        hdata["angle_reference"] = "global"

        # solve HHC problem
        results_hhc_nlp = HPM.solve_hhc(hdata, form_nlp, solver_nlp)
        results_hhc_soc = HPM.solve_hhc(hdata, form_soc, solver_soc, solver_nlp)

        @testset "Feasibility" begin
            @test results_hhc_nlp["termination_status"] == LOCALLY_SOLVED
            @test results_hhc_soc["termination_status"] == OPTIMAL
            @test isapprox(results_hhc_nlp["objective"], results_hhc_soc["objective"], atol=1e-4)
        end
    end
    @testset "SOC - Kalai-Smorodinsky bargaining with transformers" begin
        # regression: the per-unit pre-solve of the Kalai-Smorodinsky bargaining
        # principle must build the transformer reference (xfmr_arcs)
        path = joinpath(HPM.BASE_DIR,"test/data/matpower/industrial_network_hhc.m")
        data = HPM.parse_file(path)
        # no zero-sequence line or generator data: the IV models use the positive-sequence data at the triplen harmonics
        data["zero_sequence_fallback"] = true
        data["principle"] = "Kalai-Smorodinsky bargaining"

        H = [1, 3, 5, 7]
        hdata = HPM.replicate(data, H=H)

        results_hhc = HPM.solve_hhc(hdata, dHHC_SOC, solver_soc, solver_nlp)

        @test results_hhc["termination_status"] in (OPTIMAL, ALMOST_OPTIMAL)
        @test haskey(hdata["nw"]["1"], "xfmr") && !isempty(hdata["nw"]["1"]["xfmr"])
        for nh in setdiff(H, 1), load in values(hdata["nw"]["$nh"]["load"])
            @test haskey(load, "cmdmax")
            @test load["cmdmax"] >= 0.0
        end
    end
    @testset "SOC - Lossless delta winding in the zero sequence" begin
        # regression: a delta winding with r = 0 must hold its internal zero
        # sequence voltage at zero, rather than leave it free
        path = joinpath(HPM.BASE_DIR,"test/data/matpower/industrial_network_hhc.m")
        data = HPM.parse_file(path)
        # no zero-sequence line or generator data: the IV models use the positive-sequence data at the triplen harmonics
        data["zero_sequence_fallback"] = true
        data["principle"] = "maximum efficiency"
        for xfmr in values(data["xfmr"])
            xfmr["r1"] = 0.0
            xfmr["r2"] = 0.0
        end

        hdata = HPM.replicate(data, H=[1, 3, 5])
        HPM.update_hdata_with_fundamental_hpf_results!(hdata, dHHC_SOC, solver_nlp)

        # the zero sequence network is fully determined: the impedance method,
        # which refuses an underdetermined network, runs through
        hdata_imp = deepcopy(hdata)
        HPM.update_hdata_with_impedance_cmdmax!(hdata_imp, dHHC_SOC)
        @test all(haskey(load, "cmdmax") for load in values(hdata_imp["nw"]["3"]["load"]))

        pm = PMs.instantiate_model(hdata, dHHC_SOC, HPM.build_hhc;
                                   ref_extensions=[HPM.ref_add_filter!, HPM.ref_add_xfmr!, HPM.ref_add_zero_sequence!])
        results_hhc = PMs.optimize_model!(pm, optimizer=solver_soc)
        @test results_hhc["termination_status"] in (OPTIMAL, ALMOST_OPTIMAL)
        ndelta = 0
        for (x, xfmr) in PMs.ref(pm, 3, :xfmr)
            w_idx = [(x, xfmr["f_bus"], xfmr["t_bus"]), (x, xfmr["t_bus"], xfmr["f_bus"])]
            for (w, cnf) in enumerate([xfmr["cnf1"], xfmr["cnf2"]]) if cnf == 'D'
                ndelta += 1
                @test isapprox(JuMP.value(PMs.var(pm, 3, :vrx, w_idx[w])), 0.0, atol=1e-8)
                @test isapprox(JuMP.value(PMs.var(pm, 3, :vix, w_idx[w])), 0.0, atol=1e-8)
            end end
        end
        @test ndelta > 0
    end

    @testset "dHHC - harmonic units have no current rating" begin
        # the deterministic hosting capacity models bound the units only through
        # the bus voltages and edge currents: under Kalai-Smorodinsky bargaining,
        # unit 4 injects more at h = 3 than its former rating |S| / vmin
        path = joinpath(HPM.BASE_DIR,"test/data/matpower/industrial_network_hhc.m")
        data = HPM.parse_file(path)
        # no zero-sequence line or generator data: the IV models use the positive-sequence data at the triplen harmonics
        data["zero_sequence_fallback"] = true
        data["principle"] = "Kalai-Smorodinsky bargaining"
        data["angle_reference"] = "global"

        hdata = HPM.replicate(data, H=[1, 3, 5, 7])
        c_rating = hdata["nw"]["3"]["load"]["4"]["c_rating"]
        @test isapprox(c_rating, 7.115e-4, atol=1e-6)

        results_hhc = HPM.solve_hhc(hdata, dHHC_SOC, solver_soc, solver_nlp)
        @test results_hhc["termination_status"] in (OPTIMAL, ALMOST_OPTIMAL)
        @test results_hhc["solution"]["nw"]["3"]["load"]["4"]["cmd"] > 2 * c_rating
    end

    @testset "SOC - Kalai-Smorodinsky bargaining, impedance cmdmax" begin
        # with only the individual harmonic voltage limits binding, the
        # impedance method must reproduce the exact per-unit pre-solve
        path = joinpath(HPM.BASE_DIR,"test/data/matpower/industrial_network_hhc.m")
        data = HPM.parse_file(path)
        # no zero-sequence line or generator data: the IV models use the positive-sequence data at the triplen harmonics
        data["zero_sequence_fallback"] = true
        data["principle"] = "Kalai-Smorodinsky bargaining"

        hdata = HPM.replicate(data, H=[1, 3, 5, 7, 9])
        hdata["hhc_limits"] = Dict("voltage_rms" => false, "voltage_thd" => false,
                                   "current_rms" => false)
        HPM.update_hdata_with_fundamental_hpf_results!(hdata, dHHC_SOC, solver_nlp)

        hdata_exact = deepcopy(hdata)
        HPM.update_hdata_with_exact_cmdmax!(hdata_exact, dHHC_SOC, solver_soc)
        hdata_imp = deepcopy(hdata)
        HPM.update_hdata_with_impedance_cmdmax!(hdata_imp, dHHC_SOC)

        for (nw, ntw) in hdata["nw"], l in keys(ntw["load"]) if nw ≠ "1"
            cmax_exact = hdata_exact["nw"][nw]["load"][l]["cmdmax"]
            cmax_imp   = hdata_imp["nw"][nw]["load"][l]["cmdmax"]
            @test isapprox(cmax_imp, cmax_exact, rtol=1e-4, atol=1e-8)
        end end

        # the full solve skips the pre-solve when cmdmax is given
        hdata_imp["ks_cmdmax"] = "impedance"
        results_hhc = HPM.solve_hhc(hdata_imp, dHHC_SOC, solver_soc, solver_nlp)
        @test results_hhc["termination_status"] in (OPTIMAL, ALMOST_OPTIMAL)
    end

    @testset "NLP - Kalai-Smorodinsky bargaining, isolated cmdmax (dhhc paper)" begin
        # the paper computes each unit's maximum current with every other unit
        # removed from every network, which reproduces Table IV of the dhhc paper
        path = joinpath(HPM.BASE_DIR,"test/data/matpower/industrial_network_hhc.m")
        data = HPM.parse_file(path)
        # no zero-sequence line or generator data: the IV models use the positive-sequence data at the triplen harmonics
        data["zero_sequence_fallback"] = true
        data["principle"] = "Kalai-Smorodinsky bargaining"
        data["angle_reference"] = "global"

        hdata = HPM.replicate(data, H=[1, 3, 5, 7])
        hdata["ks_cmdmax"] = "isolated"
        results_hhc = HPM.solve_hhc(hdata, dHHC_NLP, solver_nlp)
        @test results_hhc["termination_status"] == LOCALLY_SOLVED
        @test isapprox(results_hhc["objective"], 1.344028870304, rtol=1e-6)
        # Table III, unit 4 at h = 3
        @test isapprox(results_hhc["solution"]["nw"]["3"]["load"]["4"]["cmd"], 1.5689e-3, rtol=1e-3)
    end

    @testset "SOC - switched-off limits are not built" begin
        # instance (i) of the dHHC paper: only the individual harmonic voltage
        # limits. Switching the cross-harmonic limits off must leave them out
        # of the model and give the same optimum as relaxing them.
        path = joinpath(HPM.BASE_DIR,"test/data/matpower/industrial_network_hhc.m")
        data = HPM.parse_file(path)
        # no zero-sequence line or generator data: the IV models use the positive-sequence data at the triplen harmonics
        data["zero_sequence_fallback"] = true
        data["principle"] = "maximum efficiency"
        data["angle_reference"] = "global"

        hdata = HPM.replicate(data, H=[1, 3, 5, 7])
        HPM.update_hdata_with_fundamental_hpf_results!(hdata, dHHC_SOC, solver_nlp)

        hdata_off = deepcopy(hdata)
        hdata_off["hhc_limits"] = Dict("voltage_rms" => false, "voltage_thd" => false,
                                       "current_rms" => false)
        hdata_rel = deepcopy(hdata)
        for bus in values(hdata_rel["nw"]["1"]["bus"])
            bus["thdmax"]  = 1e3
            bus["vmaxrms"] = 1e3
        end
        for branch in values(hdata_rel["nw"]["1"]["branch"])
            branch["c_rating"] = 1e3
        end
        for xfmr in values(hdata_rel["nw"]["1"]["xfmr"])
            xfmr["c_rating"] = 1e3
        end

        ncones(pm) = JuMP.num_constraints(pm.model, Vector{JuMP.AffExpr}, JuMP.MOI.SecondOrderCone) +
                     JuMP.num_constraints(pm.model, Vector{JuMP.VariableRef}, JuMP.MOI.SecondOrderCone)
        build(hd) = PMs.instantiate_model(hd, dHHC_SOC, HPM.build_hhc;
                        ref_extensions=[HPM.ref_add_filter!, HPM.ref_add_xfmr!, HPM.ref_add_zero_sequence!])
        pm_off, pm_rel = build(hdata_off), build(hdata_rel)

        # one rms and one thd cone per bus, and one rms cone per branch end and per
        # transformer winding are gone
        nbus    = length(PMs.ref(pm_rel, 1, :bus))
        nbranch = length(PMs.ref(pm_rel, 1, :branch))
        nxfmr   = length(PMs.ref(pm_rel, 1, :xfmr))
        @test ncones(pm_rel) - ncones(pm_off) == 2 * nbus + 2 * nbranch + 2 * nxfmr

        res_off = PMs.optimize_model!(pm_off, optimizer=solver_soc)
        res_rel = PMs.optimize_model!(pm_rel, optimizer=solver_soc)
        @test res_off["termination_status"] in (OPTIMAL, ALMOST_OPTIMAL)
        @test isapprox(res_off["objective"], res_rel["objective"], rtol=1e-5)
    end

    @testset "SOC - optional unit and generator current limits" begin
        # off by default; switched on, one cone per harmonic unit and per generator
        # that is a subtransient shunt (ideal sources and clean-bus generators are not
        # limited), each with the fundamental current subtracted from the rating
        path = joinpath(HPM.BASE_DIR,"test/data/matpower/industrial_network_hhc.m")
        data = HPM.parse_file(path)
        # no zero-sequence line or generator data: the IV models use the positive-sequence data at the triplen harmonics
        data["zero_sequence_fallback"] = true
        data["principle"] = "maximum efficiency"
        data["angle_reference"] = "global"

        hdata = HPM.replicate(data, H=[1, 3, 5, 7])
        HPM.update_hdata_with_fundamental_hpf_results!(hdata, dHHC_SOC, solver_nlp)
        @test all(haskey(ld, "cm") for ld in values(hdata["nw"]["1"]["load"]))

        ncones(pm) = JuMP.num_constraints(pm.model, Vector{JuMP.AffExpr}, JuMP.MOI.SecondOrderCone) +
                     JuMP.num_constraints(pm.model, Vector{JuMP.VariableRef}, JuMP.MOI.SecondOrderCone)
        build(hd) = PMs.instantiate_model(hd, dHHC_SOC, HPM.build_hhc;
                        ref_extensions=[HPM.ref_add_filter!, HPM.ref_add_xfmr!, HPM.ref_add_zero_sequence!])

        hd_on = deepcopy(hdata)
        hd_on["hhc_limits"] = Dict("unit_current_rms" => true, "gen_current_rms" => true)
        pm_off, pm_on = build(hdata), build(hd_on)
        nload = length(PMs.ref(pm_on, 1, :load))
        ngen  = count(g -> !HPM._gen_is_ideal_source(pm_on, g), PMs.ids(pm_on, 1, :gen))
        @test ncones(pm_on) - ncones(pm_off) == nload + ngen

        # a unit rating that leaves cap of harmonic headroom binds the harmonic rms current
        res_off = PMs.optimize_model!(pm_off, optimizer=solver_soc)
        @test res_off["termination_status"] in (OPTIMAL, ALMOST_OPTIMAL)
        nws  = [nw for nw in keys(res_off["solution"]["nw"]) if nw ≠ "1"]
        irms(res, l) = sqrt(sum(res["solution"]["nw"][nw]["load"][l]["crd"]^2 +
                                res["solution"]["nw"][nw]["load"][l]["cid"]^2 for nw in nws))
        loads = collect(keys(hdata["nw"]["1"]["load"]))
        cap   = 0.5 * minimum(irms(res_off, l) for l in loads if irms(res_off, l) > 1e-6)

        hd_cap = deepcopy(hdata)
        hd_cap["hhc_limits"] = Dict("unit_current_rms" => true)
        for ld in values(hd_cap["nw"]["1"]["load"])
            ld["c_rating"] = sqrt(ld["cm"]^2 + cap^2)
        end
        res_cap = PMs.optimize_model!(build(hd_cap), optimizer=solver_soc)
        @test res_cap["termination_status"] in (OPTIMAL, ALMOST_OPTIMAL)
        for l in loads
            @test irms(res_cap, l) ⪅ cap
        end
        @test res_cap["objective"] < res_off["objective"]
    end
end
