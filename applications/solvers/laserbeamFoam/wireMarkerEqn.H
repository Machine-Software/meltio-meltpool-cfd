// Passive wire-region marker.
//
// wireMarker labels metal that entered through the wire inlet and has not
// yet been through the melt pool.  It exists solely to pick the target
// velocity of the Darcy solidification sink in UEqn.H: unmelted wire is
// driven along the feed axis, everything else solid is driven with the
// substrate.  It is a switch, not a conserved quantity.
//
//   * transported with the volumetric flux phi in non-conservative form
//     (the -Sp(div(phi), .) companion term), so it is bounded even where
//     the discrete continuity error is not exactly zero;
//   * killed by melting -- multiplying by (1 - epsilon1) each step means a
//     fully molten cell forgets its wire identity immediately and a mushy
//     one forgets it within a few steps.  This is the physically load
//     bearing part: material that has been through the pool is bead, and
//     when it re-solidifies it must ride with the substrate, not continue
//     downwards at the feed rate;
//   * masked to zero in the gas (alpha.metal < 0.5), where the marker is
//     meaningless and where numerical smearing would otherwise let the
//     gas carry wire-ness over the substrate.
{
    fvScalarMatrix wireMarkerEqn
    (
        fvm::ddt(wireMarker)
      + fvm::div(phi, wireMarker)
      - fvm::Sp(fvc::div(phi), wireMarker)
    );

    wireMarkerEqn.solve();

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
