#!/bin/sh
set -eu

rm -f scatters.su

makewave file_out=wavelet.su dt=0.002 nt=64 fp=36 t0=0.04

for code in 1 2 3 4; do
    case "$code" in
        1) configuration=compliant_unbounded; strip_z=0 ;;
        2) configuration=compliant_halfspace; strip_z=20 ;;
        3) configuration=rigid_unbounded; strip_z=0 ;;
        4) configuration=rigid_halfspace; strip_z=20 ;;
    esac

    for field in 1 2 3 4; do
        case "$field" in
            1) field_name=total_pressure ;;
            2) field_name=scattered_pressure ;;
            3) field_name=total_particle_velocity ;;
            4) field_name=scattered_particle_velocity ;;
        esac

        output="${configuration}_${field_name}.su"
        set -x
        echo "Generating $output"
        ../scatters \
            fft=9 halfwidth=70 nstrip=41 \
            rho=1024 compressibility=4.60e-10 imk=0.0013726469 err=1e-6 \
            dxsrc=3.5 zsrc=500 nsrcs=1 \
            dxrcv=3.5 zrcv=500 nrcv=201 zstrip="$strip_z" \
            config="$code" field="$field" file_src=wavelet.su verbose=3 \
            file_out="$output"
    done
done

