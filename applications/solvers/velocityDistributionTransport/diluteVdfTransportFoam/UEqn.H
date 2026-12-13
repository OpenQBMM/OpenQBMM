// Solve the Momentum equation
MRF.correctBoundaryVelocity(U1);

fvVectorMatrix UEqn
(
    fvm::ddt(alpha1, rho1, U1) + fvm::div(alphaRhoPhi1, U1)
  + MRF.DDt(alpha1*rho1, U1)
  + phase1->turbulence().divDevRhoReff(U1)
 ==
  - fvm::Sp(Kd, U1)
  + alpha1*rho1*g
  + dragSource
  + F
  + fvOptions(alpha1, rho1, U1)
);

UEqn.relax();

fvOptions.constrain(UEqn);

if (pimple.momentumPredictor())
{
    solve
    (
        UEqn
     ==
      - alpha1*fvc::grad(p)
    );

    fvOptions.correct(U1);
}
