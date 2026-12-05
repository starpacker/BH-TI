"""Exact declared frequency labels; never quantize the frozen pole or contour."""
module P5ContourGeometry
export signed_channel
function signed_channel(ws,k;exchange=false)
    length(ws)==3 && k in 1:3 || throw(ArgumentError("three signed modes and cyclic index1..3 required"))
    ij=filter(!=(k),1:3);exchange && reverse!(ij);i,j=ij
    # The mathematical output is -ws[k]. Recomputing u+v can differ by one
    # BigFloat ulp for non-dyadic a and must not select a different field key.
    u,v=ws[i],ws[j];w=-ws[k]
    abs(u+v-w)<=16eps(BigFloat)*max(1,abs(u),abs(v)) || error("input triad does not close at declared arithmetic precision")
    i,j,u,v,w
end
end
