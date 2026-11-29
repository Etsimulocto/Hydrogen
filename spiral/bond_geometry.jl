# Bond angle reference and pure geometry functions, independent of GLMakie.
using LinearAlgebra
const BOND_REFERENCES = [
    ("Methanol", ("H","O","C"), 108.87, "NIST CCCBDB experimental"),
    ("Ethanol", ("H","O","C"), 105.40, "NIST CCCBDB experimental"),
    ("Formic acid", ("H","O","C"), 106.30, "NIST CCCBDB experimental"),
    ("Phenol", ("H","O","C"), 109.00, "NIST CCCBDB experimental"),
    ("Water", ("H","O","H"), 104.48, "NIST CCCBDB equilibrium"),
    ("Ammonia", ("H","N","H"), 106.67, "NIST CCCBDB experimental"),
    ("Methane", ("H","C","H"), 109.5, "NIST CCCBDB experimental"),
    ("Hydrogen sulfide", ("H","S","H"), 92.1, "NIST CCCBDB experimental"),
    ("Carbon dioxide", ("O","C","O"), 180.0, "Linear symmetry reference"),
    ("Boron trifluoride", ("F","B","F"), 120.0, "Trigonal symmetry reference")
]
same_triple(a,b) = a==b || a==reverse(b)
function reference_for(triple,choice)
    for ref in BOND_REFERENCES
        if same_triple(triple,ref[2]) && (choice=="Auto match" || choice==ref[1])
            return ref
        end
    end
    nothing
end
function map_measure(p,idx,triple)
    a,b,c=triple
    u=p[:,idx[a]]-p[:,idx[b]]
    v=p[:,idx[c]]-p[:,idx[b]]
    ab=norm(u);bc=norm(v)
    theta=ab*bc<=1e-12 ? missing : rad2deg(acos(clamp(dot(u,v)/(ab*bc),-1,1)))
    (;ab,bc,theta,distinct=length(unique([a,b,c]))==3)
end
