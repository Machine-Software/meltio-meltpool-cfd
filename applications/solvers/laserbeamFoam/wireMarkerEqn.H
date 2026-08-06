// Passive wire-region marker.
//
// wireMarker labels metal that entered through the wire inlet and has not
// yet been through the melt pool.  It exists solely to pick the target
// velocity of the Darcy solidification sink in UEqn.H: unmelted wire is
// driven along the feed axis, everything else solid is driven with the
// substrate.  It is a switch, not a conserved quantity, so clipping it is
// legitimate.
{
    // Advect with the METAL's own velocity, not the mixture flux.
    //
    // This is the whole difficulty.  phi at the column's lateral faces is
    // dominated by the shielding gas -- metres per second, past a wire
    // creeping down at 12 mm/s -- and upwind advection on phi therefore
    // strips the marker out of the outermost metal cells in tens of
    // microseconds.  Measured on the 150 um A3 case: the outer shell of a
    // 6-cell column had lost its marker by t = 0.5 ms and was promptly
    // dragged downstream at the substrate velocity while the core kept
    // descending -- the column sheared apart along its own skin.
    //
    // alphaPhi carries metal only, so it is ~0 across a metal/gas face
    // however fast the gas moves.  Dividing by the interpolated metal
    // fraction turns it back into the metal's velocity flux, which is what
    // the marker rides.
    const surfaceScalarField& alphaPhiMetal =
    (
        interfaceTrackingScheme == "isoAdvector"
      ? advector.alphaPhi()
      : alphaPhi10
    );

    const surfaceScalarField phiWire
    (
        "phiWire",
        alphaPhiMetal
       /max
        (
            fvc::interpolate(alpha1),
            dimensionedScalar(dimless, 1e-3)
        )
    );

    // Non-conservative form: the -Sp(div(phiWire), .) companion turns
    // div(phiWire, m) into phiWire & grad(m), and makes the implicit upwind
    // matrix an M-matrix (diagonal V/dt + sum(max(-F_f, 0))), so the marker
    // stays bounded no matter what phiWire does in nearly empty cells.
    fvScalarMatrix wireMarkerEqn
    (
        fvm::ddt(wireMarker)
      + fvm::div(phiWire, wireMarker)
      - fvm::Sp(fvc::div(phiWire), wireMarker)
    );

    wireMarkerEqn.solve();

    // Two algebraic corrections:
    //  * (1 - epsilon1): melting destroys wire identity.  This is the load
    //    bearing one -- material that has been through the pool is bead, and
    //    when it re-solidifies it must ride out with the substrate rather
    //    than keep descending at the feed rate.
    //  * pos0(alpha - 0.5): the marker is meaningless in the gas (DC = 0
    //    there anyway); belt and braces against any residual smearing.
    wireMarker =
        max(min(wireMarker, 1.0), 0.0)
       *(1.0 - epsilon1)
       *pos0(alpha1 - 0.5);

    wireMarker.correctBoundaryConditions();

    Info<< "wireMarker: min = " << min(wireMarker).value()
        << "  max = " << max(wireMarker).value()
        << "  sum(V) = " << gSum(wireMarker.primitiveField()*mesh.V())
        << " m3" << endl;
}
