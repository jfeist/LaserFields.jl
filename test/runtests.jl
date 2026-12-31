using LaserFields
using FFTW
using Test

@testset "LaserFields.jl" begin
    using LaserFields
    using LaserFields: SVector, GaussianLaserField, SinExpLaserField, LinearFlatTopLaserField, Linear2FlatTopLaserField, InterpolatingLaserField

    general_args = (is_vecpot=true, E0=1.5, ω0=0.12, t0=500., chirp=0., ϕ0=0.8π)
    general_args_nonvec = (is_vecpot=false, E0=1.5, ω0=0.12, t0=500., chirp=0., ϕ0=0.8π)
    test_fields = [
        GaussianLaserField(;      general_args..., σ=100.),
        SinExpLaserField(;        general_args..., T=800., exponent=2),
        SinExpLaserField(;        general_args..., T=800., exponent=4),
        SinExpLaserField(;        general_args..., T=800., exponent=7),
        LinearFlatTopLaserField(; general_args_nonvec..., Tflat=400., Tramp=150),
        Linear2FlatTopLaserField(;general_args..., Tflat=400., Tramp=150),
    ]

    @testset "General arguments" begin
        expected_is_vecpot = [true, true, true, true, false, true]
        for (i, lf) in enumerate(test_fields)
            @test lf.is_vecpot == expected_is_vecpot[i]
        @test lf.E0 == 1.5
        @test lf.ω0 == 0.12
        @test lf.t0 == 500
        @test lf.chirp == 0.0
        @test lf.ϕ0 == 0.8π
        end
    end

    @testset "Time-domain field values" begin
        sample_t_shifts = (-0.2, 0.0, 0.3)
        expected_E_values = [
            [-0.4733721103340174, 1.213525491562421, 0.43939711942241655],
            [-0.46657740126715147, 1.213525491562421, 0.4560190763122897],
            [-0.4696176702845257, 1.213525491562421, 0.44856301902567197],
            [-0.47415631450844775, 1.213525491562421, 0.4374727545356417],
            [1.4265847744427302, 0.8816778784387098, -1.4265847744427274],
            [-0.4635254915624215, 1.213525491562421, 0.4635254915624302],
        ]
        expected_A_values = [
            [11.823200448244128, 7.347315653655915, -11.742442578919206],
            [11.868113281037923, 7.347315653655915, -11.843028666243946],
            [11.848054069403913, 7.347315653655915, -11.798022564282457],
            [11.818028803324419, 7.347315653655915, -11.730833895083071],
            [0.0, 0.0, 0.0],
            [11.888206453689419, 7.347315653655915, -11.888206453689396],
        ]
        expected_E_posfreq_values = [
            [ComplexF64(-0.2366860551670087, 0.7073805747087495), ComplexF64(0.6067627457812105, 0.4408389392193549), ComplexF64(0.21969855971120827, -0.7075431243057029)],
            [ComplexF64(-0.23328870063357574, 0.7114637065144673), ComplexF64(0.6067627457812105, 0.4408389392193549), ComplexF64(0.22800953815614486, -0.7115150383005721)],
            [ComplexF64(-0.23480883514226286, 0.7096391697345191), ComplexF64(0.6067627457812105, 0.4408389392193549), ComplexF64(0.22428150951283599, -0.7097408968808412)],
            [ComplexF64(-0.23707815725422388, 0.7069101152176173), ComplexF64(0.6067627457812105, 0.4408389392193549), ComplexF64(0.21873637726782086, -0.7070857016210783)],
            [ComplexF64(0.7132923872213651, 0.23176274578121075), ComplexF64(0.4408389392193549, -0.6067627457812105), ComplexF64(-0.7132923872213637, -0.23176274578121514)],
            [ComplexF64(-0.23176274578121075, 0.7132923872213651), ComplexF64(0.6067627457812105, 0.4408389392193549), ComplexF64(0.2317627457812151, -0.7132923872213638)],
        ]
        expected_A_posfreq_values = [
            [ComplexF64(5.911600224122064, 1.9207953490721235), ComplexF64(3.6736578268279576, -5.0563562148434205), ComplexF64(-5.871221289459603, -1.907675437887428)],
            [ComplexF64(5.934056640518961, 1.9280918810662835), ComplexF64(3.6736578268279576, -5.0563562148434205), ComplexF64(-5.921514333121973, -1.9240166383568338)],
            [ComplexF64(5.924027034701957, 1.924833064590886), ComplexF64(3.6736578268279576, -5.0563562148434205), ComplexF64(-5.899011282141228, -1.9167049538678569)],
            [ComplexF64(5.909014401662209, 1.9199551644239556), ComplexF64(3.6736578268279576, -5.0563562148434205), ComplexF64(-5.865416947541536, -1.9057894928745776)],
            [ComplexF64(0.0, 0.0), ComplexF64(0.0, 0.0), ComplexF64(0.0, 0.0)],
            [ComplexF64(5.944103226844709, 1.9313562148434231), ComplexF64(3.6736578268279576, -5.0563562148434205), ComplexF64(-5.944103226844698, -1.9313562148434595)],
        ]

        for (i, lf) in enumerate(test_fields)
            TX = LaserFields.TX(lf)
            sample_times = [lf.t0 + shift * TX for shift in sample_t_shifts]
            for (j, t) in enumerate(sample_times)
                @test E_field(lf, t) ≈ expected_E_values[i][j] atol=1e-12
                @test E_posfreq(lf, t) ≈ expected_E_posfreq_values[i][j] atol=1e-12
                @test E_field(lf, t) ≈ E_posfreq(lf, t) + conj(E_posfreq(lf, t)) atol=1e-12
                if lf.is_vecpot
                    @test A_field(lf, t) ≈ expected_A_values[i][j] atol=1e-12
                    @test A_posfreq(lf, t) ≈ expected_A_posfreq_values[i][j] atol=1e-12
                    @test A_field(lf, t) ≈ A_posfreq(lf, t) + conj(A_posfreq(lf, t)) atol=1e-12
                end
            end

            t_before = start_time(lf) - 0.1 * TX
            t_after = end_time(lf) + 0.1 * TX
            if lf isa GaussianLaserField
                @test abs(E_field(lf, t_before)) < 1e-12
                @test abs(E_field(lf, t_after)) < 1e-12
                @test abs(A_field(lf, t_before)) < 1e-12
                @test abs(A_field(lf, t_after)) < 1e-12
            else
                @test E_field(lf, t_before) == 0
                @test E_field(lf, t_after) == 0
                if lf.is_vecpot
                    @test A_field(lf, t_before) == 0
                    @test A_field(lf, t_after) == 0
                end
            end
        end
    end

    @testset "LaserFieldCollection" begin
        lfc = LaserFieldCollection(test_fields)
        lfc_vecpot = LaserFieldCollection((test_fields[1], test_fields[2], test_fields[3], test_fields[4], test_fields[6]))
        sample_t_shifts = (-0.2, 0.0, 0.3)
        @test lfc isa LaserFieldCollection
        @test length(lfc.lfs) == 6
        @test lfc(500.) == sum(lf(500.) for lf in test_fields)
        @test E_field(lfc, 300.) == sum(E_field(lf, 300.) for lf in test_fields)
        @test E_posfreq(lfc, 300.) == sum(E_posfreq(lf, 300.) for lf in test_fields)
        for shift in sample_t_shifts
            t = lfc.lfs[1].t0 + shift * LaserFields.TX(lfc)
            @test E_field(lfc, t) ≈ E_posfreq(lfc, t) + conj(E_posfreq(lfc, t)) atol=1e-12
        end
        @test A_field(lfc_vecpot, 300.) == sum(A_field(lf, 300.) for lf in (test_fields[1], test_fields[2], test_fields[3], test_fields[4], test_fields[6]))
        @test A_posfreq(lfc_vecpot, 300.) == sum(A_posfreq(lf, 300.) for lf in (test_fields[1], test_fields[2], test_fields[3], test_fields[4], test_fields[6]))
        for shift in sample_t_shifts
            t = lfc_vecpot.lfs[1].t0 + shift * LaserFields.TX(lfc_vecpot)
            @test A_field(lfc_vecpot, t) ≈ A_posfreq(lfc_vecpot, t) + conj(A_posfreq(lfc_vecpot, t)) atol=1e-12
        end
        @test E_fourier(lfc, 1.) == sum(E_fourier(lf, 1.) for lf in test_fields)
        @test A_fourier(lfc_vecpot, 1.) == sum(A_fourier(lf, 1.) for lf in (test_fields[1], test_fields[2], test_fields[3], test_fields[4], test_fields[6]))
        @test start_time(lfc) == minimum(start_time, test_fields)
        @test end_time(lfc) == maximum(end_time, test_fields)
    end

    @testset "read-in field vecpot" begin
        lf = InterpolatingLaserField("laserdat.dat", is_vecpot=true)
        @test lf.is_vecpot == true
        @test lf.E0 == 0.15985607526339093
        @test lf.ω0 == 0.16132596121126513
        @test lf.t0 == 353.37042585063125
        @test lf.duration == 700.0
        @test lf.ϕ0 == 0.0
        @test lf.chirp == 0.0
        @test lf.datafile == "laserdat.dat"
        @test start_time(lf) == 0.0
        @test end_time(lf) == 700.0
        @test_throws ErrorException E_posfreq(lf, 350.0)
        @test_throws ErrorException A_posfreq(lf, 350.0)
    end

    @testset "read-in field e-field" begin
        lf = InterpolatingLaserField("laserdat.dat", is_vecpot=false)
        @test lf.is_vecpot == false
        @test lf.E0 == 0.996830886761803
        @test lf.ω0 == 0.16009446532415655
        @test lf.t0 == 343.63364005991866
        @test lf.duration == 700.0
        @test lf.ϕ0 == 0.0
        @test lf.chirp == 0.0
        @test lf.datafile == "laserdat.dat"
        @test start_time(lf) == 0.0
        @test end_time(lf) == 700.0
        @test_throws ErrorException E_posfreq(lf, 350.0)
        @test_throws ErrorException A_posfreq(lf, 350.0)
    end

    @testset "LaserField" begin
        @testset "working" begin
            lf = LaserField(form="gaussianI", is_vecpot=true, phase_pi=1, duration_as=100.,
                            peak_time_as=400, intensity_Wcm2=1e14, lambda_nm=12., linear_chirp_rate_w0as=0.)
            @test lf isa GaussianLaserField
            @test lf.is_vecpot == true
            @test lf.σ == 100. * LaserFields.au_as / sqrt(log(16.))
            @test lf.t0 == 400. * LaserFields.au_as
            @test lf(lf.t0) == lf.E0
            @test lf.ϕ0 ≈ π
        end
        @testset "continuity constraints" begin
            @test_throws ErrorException LaserField(form="linear", is_vecpot=true, phase_pi=0.0, duration_as=100., rampon_as=20.,
                                                   peak_time_as=400, intensity_Wcm2=1e14, lambda_nm=12., linear_chirp_rate_w0as=0.)
            @test_throws ErrorException LaserField(form="sin_exp", is_vecpot=true, phase_pi=0.0, duration_as=100., form_exponent=1.0,
                                                   peak_time_as=400, intensity_Wcm2=1e14, lambda_nm=12., linear_chirp_rate_w0as=0.)
        end
        @testset "overspecified parameters" begin
            @test_throws ErrorException LaserField(form="gaussianI", is_vecpot=true, phase_pi=0.5, duration=10., duration_as=100.,
                                                   peak_time_as=400, intensity_Wcm2=1e14, lambda_nm=12., linear_chirp_rate_w0as=0.)
            @test_throws ErrorException LaserField(form="gaussianI", is_vecpot=true, phase_pi=0.5, duration_as=100.,
                                                   peak_time=0., peak_time_as=400, intensity_Wcm2=1e14, lambda_nm=12., linear_chirp_rate_w0as=0.)
            @test_throws ErrorException LaserField(form="gaussianI", is_vecpot=true, phase_pi=0.5, duration_as=100.,
                                                   peak_time_as=400, E0=0.3, intensity_Wcm2=1e14, lambda_nm=12., linear_chirp_rate_w0as=0.)
        end
        @testset "missing parameters" begin
            @test_throws ErrorException LaserField(form="gaussianI", is_vecpot=true, phase_pi=0.5,
                                                   peak_time_as=400, intensity_Wcm2=1e14, lambda_nm=12., linear_chirp_rate_w0as=0.)
            @test_throws ErrorException LaserField(form="gaussianI", is_vecpot=true, phase_pi=0.5, duration_as=100.,
                                                   intensity_Wcm2=1e14, lambda_nm=12., linear_chirp_rate_w0as=0.)
            @test_throws ErrorException LaserField(form="gaussianI", is_vecpot=true, phase_pi=0.5, duration_as=100.,
                                                   peak_time_as=400, lambda_nm=12., linear_chirp_rate_w0as=0.)
        end
    end

    @testset "Teff" begin
        refTs = Dict("gaussianI"  => [      1064.4670194312,      752.69184778925,       614.5703202121,      532.23350971561,      476.04412305096 ],
                     "gaussianF"  => [      752.69184778925,      532.23350971561,      434.56684093796,      376.34592389463,      336.61402755334 ],
                     "sin2"       => [                  375,             273.4375,          225.5859375,      196.38061523438,      176.19705200195 ],
                     "sin4"       => [             273.4375,      196.38061523438,      161.18025779724,      139.94993409142,      125.37068761958 ],
                     "linear"     => [      1066.6666666667,                 1040,      1028.5714285714,      1022.2222222222,      1018.1818181818 ],
                     "linear2"    => [                 1075,            1054.6875,         1045.1171875,      1039.2761230469,      1035.2394104004 ])
        for (form, Teffs) in refTs
            for (n_photon, T) in enumerate(Teffs)
                is_vecpot = form == "linear" ? false : true
                lf = LaserField(form=form, is_vecpot=is_vecpot, duration=1000., rampon=100., E0=1., omega=1., t0=0.)
                @test Teff(lf,n_photon) ≈ T
            end
        end
    end

    @testset "Fourier transform" begin
        # Test the Fourier transform of the laser fields
        # Compare the analytical and numerical Fourier transforms
        @testset "chirp $(chirp)" for chirp in (0.0011, -0.0009, -1e-3, -1e-20, 0, 1e-20, 1e-3, 0.0009, 0.0011)
            general_args = (is_vecpot=true, E0=1.5, ω0=0.12, t0=500., chirp=chirp, ϕ0=0.8π)
            @testset "laserfield($lf)" for lf in [
                GaussianLaserField(;      general_args..., σ=100.),
                SinExpLaserField(;        general_args..., T=100., exponent=2),
                SinExpLaserField(;        general_args..., T=100., exponent=4),
                SinExpLaserField(;        general_args..., T=100., exponent=7),
                LinearFlatTopLaserField(; merge(general_args, (is_vecpot=false,))..., Tflat=400., Tramp=150),
                Linear2FlatTopLaserField(;general_args..., Tflat=400., Tramp=150),
                ]
                if lf isa Union{LinearFlatTopLaserField,Linear2FlatTopLaserField} && chirp != 0
                    # Skip the test for LinearFlatTopLaserField with non-zero chirp
                    # because the analytical Fourier transform is not implemented for this case
                    continue
                end
                T = end_time(lf) - start_time(lf)
                t0 = start_time(lf) - 5T
                t1 = end_time(lf) + 5T
                dt = LaserFields.TX(lf) / 100
                ts = t0:dt:t1
                ωs = 2π * fftfreq(length(ts), 1/dt)
                Eω = E_fourier.(lf,ωs)
                Eω2 = fft(lf.(ts)) .* dt ./ sqrt(2π)
                # FFT acts as if ts[1] was t=0, shift to the correct value
                @. Eω2 *= exp(-1im * ts[1] * ωs)

                atol = lf isa LinearFlatTopLaserField ? 0.02 : 1e-3
                @test all(isapprox.(Eω, Eω2, atol=atol))
            end
        end
    end

    @testset "no oscillation" begin
        args = (E0=1.5, t0=500., duration=300., rampon=80.)
        for (form,exponent) in (("gaussianF",1), ("gaussianI",1), ("sin2",2), ("sin4",4), ("sin_exp",3.5), ("sin_exp",3), ("linear",1), ("linear2",1)), is_vecpot in (false,true)
            is_vecpot && form == "linear" && continue
            lf = LaserField(; form, is_vecpot, lambda_nm=0, phase_pi=0, linear_chirp_rate_w0as=0, form_exponent=exponent, args...)
            @test lf.ω0 == 0
            @test LaserFields.TX(lf) == Inf
            @test lf == LaserField(; form, is_vecpot, omega=0., form_exponent=exponent, args...)
            ts = LinRange(start_time(lf), end_time(lf), 20001)
            Es = lf.(ts)
            # the maximum of |E| is E0
            @test maximum(abs, Es) ≈ 1.5 rtol=1e-5
            is_vecpot || @test Es ≈ envelope.(lf,ts)
            for t in ts[7:1234:end]
                @test E_field(lf,t) ≈ 2real(E_posfreq(lf,t)) atol=1e-13
                if is_vecpot
                    @test A_field(lf,t) ≈ 2real(A_posfreq(lf,t)) atol=1e-12
                    @test E_field(lf,t) ≈ -(A_field(lf,t+1e-3)-A_field(lf,t-1e-3))/2e-3 atol=1e-6
                end
            end
            if isinteger(exponent)
                for ω in (-0.1,0.,0.01,0.05,0.1)
                    @test E_fourier(lf,ω) ≈ sum(@. Es * cis(-ω*ts)) * step(ts)/√(2π) atol=1e-3
                end
            end
            @test E_field(LaserField(; form, is_vecpot, omega=0, polarization="x", form_exponent=exponent, args...), 430.) == [lf(430.),0,0]
            for kw in ((phase_pi=0.5,), (ϕ0=1.,), (chirp=1e-4,), (linear_chirp_rate_w0as=1e-4,), (polarization=[1,im,0],), (polarization=[im,0,0],))
                @test_throws ArgumentError LaserField(; form, is_vecpot, omega=0, form_exponent=exponent, args..., kw...)
            end
        end
        # collections with fields without oscillation
        lf1 = LaserField(; form="sin2", is_vecpot=true, omega=0, args...)
        lf2 = LaserField(; form="sin2", is_vecpot=true, omega=0.2, args...)
        coll = LaserFieldCollection([lf1,lf2])
        @test LaserFields.TX(coll) == 2π/0.2
        @test coll(430.) == lf1(430.) + lf2(430.)
        @test_throws ArgumentError PolarizedLaserField(coll, [1,im,0])
        # the frequency always has to be given
        @test_throws ErrorException LaserField(; form="sin2", is_vecpot=true, args...)
    end

    @testset "constants" begin
        # CODATA 2022, W/cm^2 is given by the other constants. I = ε0 c E0^2 / 2 for E0 = 1 a.u. in SI units
        @test 1/LaserFields.au_wcm2toel2 ≈ 0.5 * 8.8541878188e-12 * 299792458 * 5.14220675112e11^2 * 1e-4 rtol=1e-9
        @test 1/LaserFields.au_wcm2 ≈ 6.4364099094e15 rtol=1e-10
        @test LaserFields.au_c ≈ 299792458 * LaserFields.au_m / (1e18*LaserFields.au_as) rtol=1e-9
    end

    @testset "Polarization" begin
        pulse_args = (form="gaussianI", E0=1.5, ω0=0.12, t0=500., duration=200., chirp=1e-4)
        mk(; kw...) = LaserField(; is_vecpot=true, ϕ0=0.3π, pulse_args..., kw...)
        lf = mk()
        ts = 300.:7.3:700.
        ωs = (-0.13, -0.05, 0.02, 0.12, 0.15)
        timefuns = (E_field, A_field, E_posfreq, A_posfreq)
        fourierfuns = (E_fourier, A_fourier)

        @testset "along z" begin
            # whether the result is a number or a vector only depends on whether polarization is given, not on its value
            @test mk(polarization=nothing) === lf
            @test lf(480.) isa Float64
            for pol in ("z", "Z", :z, "0,0,2", [0,0,1], [0.,0.,1.], [0,0,1+0im])
                @test mk(polarization=pol) === PolarizedLaserField(lf, "z")
            end
            lfz, lfm = mk(polarization="z"), mk(polarization="0,0,-1")
            for (funs,xs) in ((timefuns,ts), (fourierfuns,ωs)), f in funs, x in xs
                @test f(lfz,x) isa SVector{3}
                @test f(lfz,x) == [0,0,f(lf,x)]
                @test f(lfm,x) == [0,0,-f(lf,x)]
            end
            @test lfz(480.) == E_field(lfz,480.)
        end

        @testset "linear" begin
            for (pol,e) in ("x"=>[1,0,0], "y"=>[0,1,0], "1,0,1"=>[1,0,1]/√2, "1 0 1"=>[1,0,1]/√2, [1,-2,2]=>[1,-2,2]/3)
                lfp = mk(polarization=pol)
                @test lfp isa PolarizedLaserField
                @test lfp.pol ≈ e
                @test eltype(lfp.pol) == Float64
                @test all(f(lfp,t) ≈ e * f(lf,t) for f in timefuns, t in ts)
                @test all(E_fourier(lfp,ω) ≈ e * E_fourier(lf,ω) for ω in ωs)
                @test all(A_fourier(lfp,ω) ≈ e * A_fourier(lf,ω) for ω in ωs)
            end
            # rounding errors do not change the direction, SVectors are also normalized
            @test mk(polarization=[sin(π),0,-cos(π)]).pol === SVector(0.,0.,1.)
            @test PolarizedLaserField(lf, mk(polarization="x").pol * 3).pol == [1,0,0]
        end

        @testset "elliptical, ε=$ε, is_vecpot=$is_vecpot" for ε in (1, -1, 0.4), is_vecpot in (true, false)
            # definition: minor axis with a phase shift of -π/2
            e1, e2 = [2,1,0]/√5, [-1,2,0]/√5
            lfp = mk(; is_vecpot, polarization=e1+im*ε*e2)
            lf1 = mk(; is_vecpot)
            lf2 = mk(; is_vecpot, ϕ0=0.3π-π/2)
            funs = is_vecpot ? (E_field, A_field) : (E_field,)
            for f in funs
                @test all(isapprox(f(lfp,t), (e1*f(lf1,t) + ε*e2*f(lf2,t))/√(1+ε^2), atol=1e-12) for t in ts)
            end
            @test all(E_field(lfp,t) ≈ 2real(E_posfreq(lfp,t)) for t in ts)
            @test all(E_fourier(lfp,ω) ≈ (e1*E_fourier(lf1,ω) + ε*e2*E_fourier(lf2,ω))/√(1+ε^2) for ω in ωs)
        end

        @testset "conventions" begin
            cw(ε) = LaserField(form="linear", is_vecpot=false, E0=1.5, ω0=0.12, t0=0., duration=1e4, rampon=100., polarization=[1,im*ε,0])
            T = 2π/0.12
            tc = (0:99) .* (T/100)
            for ε in (0, 0.4, 1, -1)
                Es = [E_field(cw(ε),t) for t in tc]
                # cycle-averaged intensity does not depend on ε, peak field strength is E0/√(1+ε²)
                @test sum(sum(abs2,E) for E in Es)/100 ≈ 1.5^2/2
                @test maximum(sqrt(sum(abs2,E)) for E in Es) ≈ 1.5/√(1+ε^2)
                # ε > 0: counterclockwise rotation from x to y
                rot = sum(Es[i][1]*Es[mod1(i+1,100)][2] - Es[i][2]*Es[mod1(i+1,100)][1] for i in 1:100)
                @test sign(round(rot, digits=10)) == sign(ε)
            end
        end

        @testset "phase" begin
            # any complex vector is possible, E(t) = Re(p) E₁(t) + Im(p) E₂(t), where E₂ has a phase of -π/2
            for p in ([im,0,0], [0,0,im], [1+im,1+im,0], [1,2im,0], [2im,1,0], [im,1,0], [1,1+im,0], [1+2im,0.3-im,0.7im]), is_vecpot in (true,false)
                lfp, lf1, lf2 = mk(; is_vecpot, polarization=p), mk(; is_vecpot), mk(; is_vecpot, ϕ0=-0.2π)
                pn = p/sqrt(sum(abs2,p))
                @test lfp.pol ≈ pn
                @test all(isapprox(E_field(lfp,t), real(pn)*lf1(t) + imag(pn)*lf2(t), atol=1e-13) for t in ts)
                is_vecpot && @test all(isapprox(A_field(lfp,t), real(pn)*A_field(lf1,t) + imag(pn)*A_field(lf2,t), atol=1e-12) for t in ts)
                @test all(isapprox(E_fourier(lfp,ω), real(pn)*E_fourier(lf1,ω) + imag(pn)*E_fourier(lf2,ω), atol=1e-11) for ω in ωs)
            end
            # a phase of p adds to the phase of the pulse
            for p in ([1,0,0], [1,0.5im,0], [1,im,0], [0,0,1]), α in (π/2, 0.3, -2.)
                @test all(isapprox(E_field(mk(polarization=cis(α)*p),t), E_field(mk(polarization=p, ϕ0=0.3π-α),t), atol=1e-12) for t in ts)
            end
            lfz, lfz2 = mk(polarization="0,0,1+i"), mk(ϕ0=0.05π)
            @test all(isapprox(f(lfz,t), [0,0,f(lfz2,t)], atol=1e-12) for f in timefuns, t in ts)
            @test all(isapprox(f(lfz,ω), [0,0,f(lfz2,ω)], atol=1e-10) for f in fourierfuns, ω in ωs)
        end

        @testset "input syntax" begin
            for (p,v) in ("1,i,0"=>[1,im,0], "1 0.5I 0"=>[1,0.5im,0], "0, 1.5e1, +15j"=>[0,1,im], "i,-1,0"=>[im,-1,0], "1,-.5im,0"=>[1,-0.5im,0],
                          "2.d0-1e-1im\t1+.2i  0"=>[2-0.1im,1+0.2im,0], "1e0-i,1+i,0"=>[1-im,1+im,0], [1,"0.5i",0]=>[1,0.5im,0], ("1","0","-1")=>[1,0,-1])
                @test mk(polarization=p).pol ≈ v/sqrt(sum(abs2,v))
            end
            for p in ("a", "1,2", "1,2,3,4", "1,2,a", "1,2*3,0", "1+,0,1", "1+5,0,1", "i5,0,1", "1e,0,1", "1,ii,0", "1,1+-i,0", "1,1i+1,0", "1,1 + i,0",
                      "0,0,0", "NaN,0,1", "Inf,0,1", "", [1,0], [0,0,0], [NaN,0,1], [1,"a",0])
                @test_throws ArgumentError mk(polarization=p)
            end
        end

        @testset "reference values" begin
            # calculated with high precision from the definition with major and minor axes. the Fortran and Python versions of
            # the library are tested with the same values
            pulse = GaussianLaserField(is_vecpot=true, E0=1.5, ω0=0.12, t0=500., chirp=1e-4, ϕ0=0.3π, σ=100.)
            refs = [
                (PolarizedLaserField(pulse, "2-0.4i,1+0.8i,0"),
                 [[0.8482644586220988, 0.7188183259080492, 0.0], [-0.5306380113906067, -0.7692080395030381, 0.0], [-0.9152111652190672, -0.16136477079333497, 0.0]],
                 [[-7.0558393123822185, 0.6386208170176739, 0.0], [9.618473271651746, 1.7584298653521202, 0.0], [-3.5623586923640196, -4.544102171010754, 0.0]],
                 [[35.057508065763805-3.498971055274114im, 12.475642173061289-18.267617188554837im, 0.0+0.0im], [-32.51446873750699-26.009349926764415im, -0.6263479868949293-26.135732055763988im, 0.0+0.0im]]),
                (PolarizedLaserField(pulse, "1,-2,2"),
                 [[0.38779509692057346, -0.7755901938411469, 0.7755901938411469], [-0.29389262614623657, 0.5877852522924731, -0.5877852522924731], [-0.3197905701372971, 0.6395811402745942, -0.6395811402745942]],
                 [[-2.1631613314335816, 4.326322662867163, -4.326322662867163], [3.3709041432289477, -6.741808286457895, 6.741808286457895], [-1.8734825907105304, 3.7469651814210607, -3.7469651814210607]],
                 [[13.260309643992327-4.056501625149796im, -26.520619287984655+8.113003250299592im, 26.520619287984655-8.113003250299592im], [-10.541257726495772-12.548053114500426im, 21.082515452991544+25.096106229000853im, -21.082515452991544-25.096106229000853im]]),
            ]
            for (lfp, E, A, F) in refs
                @test all(isapprox(E_field(lfp,t), x, atol=1e-11) for (t,x) in zip((470.,500.,585.), E))
                @test all(isapprox(A_field(lfp,t), x, atol=1e-11) for (t,x) in zip((470.,500.,585.), A))
                @test all(isapprox(E_fourier(lfp,ω), x, atol=1e-10) for (ω,x) in zip((0.11,-0.13), F))
            end
        end

        @testset "parameters of the pulse" begin
            lfp = mk(polarization=[1,im,0])
            @test (lfp.E0, lfp.ω0, lfp.t0, lfp.σ, lfp.is_vecpot) == (lf.E0, lf.ω0, lf.t0, lf.σ, true)
            @test lfp.pulse === lf
            @test :E0 in propertynames(lfp)
            for f in (start_time, end_time, LaserFields.TX, l->Teff(l,2), l->envelope(l,480.))
                @test f(lfp) == f(lf)
            end
        end

        @testset "collections" begin
            lfz, lfx, lfc = mk(polarization="z"), mk(polarization="x"), mk(polarization=[-0.5im,1,0], ω0=0.2)
            for lfs in ((lfz, lfx, lfc), (lfx, lfc), (lfz, lfz), (lf, mk(ω0=0.2))), coll in (LaserFieldCollection(lfs), LaserFieldCollection(collect(lfs)))
                @test all(f(coll,x) ≈ sum(f(l,x) for l in lfs) for (funs,xs) in ((timefuns,ts), (fourierfuns,ωs)) for f in funs, x in xs)
            end
            coll = LaserFieldCollection((lfz, lfx, lfc))
            @test LaserFieldCollection([lfz,coll])(480.) ≈ lfz(480.) + coll(480.)
            # either all or none of the fields have a polarization
            colls = LaserFieldCollection([lf,lf])
            for lfs in ((lf, lfz), (lfx, lf), (lfx, lfc, lf), (lf, lf, lfx), (lf, coll), (colls, lfx), (colls, coll))
                @test_throws ArgumentError LaserFieldCollection(lfs)
                @test_throws ArgumentError LaserFieldCollection(collect(lfs))
            end
            @test coll(480.) isa SVector{3,Float64}
            @test envelope(coll,480.) ≈ 3*envelope(lf,480.)
            @test LaserFields.TX(coll) == 2π/0.2
            # the type of the result can be inferred
            for l in (lf, lfx, lfc, coll, LaserFieldCollection([lf,lf])), f in timefuns
                @inferred f(l,480.)
            end
            # a collection of fields without polarization can get one as a whole
            collz = LaserFieldCollection([lf, mk(ω0=0.2)])
            @test collz(480.) isa Float64
            @test all(PolarizedLaserField(collz,"z")(t) ≈ [0,0,collz(t)] for t in ts)
            collp = PolarizedLaserField(collz, [1,im,0])
            collp2 = LaserFieldCollection([mk(polarization=[1,im,0]), mk(ω0=0.2, polarization=[1,im,0])])
            @test all(E_field(collp,t) ≈ E_field(collp2,t) for t in ts)
            @test all(E_fourier(collp,ω) ≈ E_fourier(collp2,ω) for ω in ωs)
            @test_throws ArgumentError PolarizedLaserField(coll, "x")
            @test_throws ArgumentError PolarizedLaserField(lfx, "y")
        end

        @testset "readin" begin
            lfr = InterpolatingLaserField("laserdat.dat", is_vecpot=true)
            lfp = LaserField(form="readin", is_vecpot=true, datafile="laserdat.dat", polarization="1,1,0")
            @test all(E_field(lfp,t) ≈ [1,1,0]/√2 * E_field(lfr,t) for t in 0.:50.:700.)
            @test_throws ArgumentError PolarizedLaserField(lfr, [1,im,0])
            @test_throws ArgumentError PolarizedLaserField(lfr, [im,0,0])
            @test_throws ArgumentError PolarizedLaserField(LaserFieldCollection([lf,lfr]), [1,im,0])
        end

        @testset "symmetry" begin
            sym(pols...) = Tuple(polarization_symmetry([mk(polarization=p) for p in pols]))
            # z_fields, xy_fields, single_axis, coplanar
            @test sym("z") == (true, false, true, true)
            @test sym("z", "0,0,-1") == (true, false, true, true)
            @test sym("x") == (false, true, true, true)
            @test sym("1,0,1", "-1,0,-1") == (true, true, true, true)
            @test sym("x", "y") == (false, true, false, true)
            @test sym("1,0.1i,0") == (false, true, false, true)
            @test sym("x", "z") == (true, true, false, true)
            @test sym("x", "z", "1,0,3") == (true, true, false, true)
            @test sym("1,i,0", "z") == (true, true, false, false)
            @test sym("1+i,1+i,0", "-1,-1,0") == (false, true, true, true)
            @test sym("i,0,0", "x") == (false, true, true, true)
            @test sym("0,0,i", "0,0,1+i", "z") == (true, false, true, true)
            @test sym("0.1+0.3i,0.7+2.1i,0.3+0.9i", "0.1,0.7,0.3") == (true, true, true, true)
            @test sym("0.1+1e-13i,0.7+7e-13i,0.3+3e-13i", "0.1,0.7,0.3") == (true, true, true, true)
            @test sym("1,2i,0", "2i,1,0") == (false, true, false, true)
            @test sym("0,1,i") == (true, true, false, true)
            lfz, lfx = mk(polarization="z"), mk(polarization="x")
            @test polarization_symmetry(lfz) == polarization_symmetry([lfz])
            @test polarization_symmetry(LaserFieldCollection((lfz,lfx))) == polarization_symmetry((lfz,lfx))
            # the direction of fields without polarization is not defined
            for l in (lf, [lf], (lfx,lf), LaserFieldCollection([lf,lf]))
                @test_throws ArgumentError polarization_symmetry(l)
            end
        end
    end
end
