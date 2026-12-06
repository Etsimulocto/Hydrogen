# Quantum Circuit Lab v0.3 | reference threshold and bare nucleus field model
# No inferred diode/inductor or invented Eighth Field.
using Printf
const Q=1.602176634e-19
const H=6.62607015e-34
const C=299792458.0
const EPS=8.8541878188e-12
const KB=1.380649e-23
function response(z, ie, wavelength, temperature, radius, field, magnetic)
    @assert 1<=z<=10 && ie>0 && wavelength>0 && temperature>=0 && radius>0
    photon=H*C/(wavelength*1e-9*Q)
    thermal=KB*temperature/Q
    r=radius*1e-12
    potential=z*Q/(4*pi*EPS*r)
    electric=potential/r
    # These are energy scales, NOT transition probabilities or Stark/Zeeman spectra.
    stark=abs(field)*r
    zeeman=5.7883818e-5*abs(magnetic)
    (;photon,thermal,potential,electric,stark,zeeman,allowed=photon>=ie,excess=max(0,photon-ie))
end
if abspath(PROGRAM_FILE)==@__FILE__
    z,ie,w,t,r,f,b=parse.(Float64,ARGS)
    v=response(z,ie,w,t,r,f,b)
    @printf("%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%d,%.12g\n",v.photon,v.thermal,v.potential,v.electric,v.stark,v.zeeman,Int(v.allowed),v.excess)
end
