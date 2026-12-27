function sigma = parachorIFT(rhoL, rhoV, x, y, molarMass, parachor)
%Interfacial tension [N/m] from phase densities and compositions (Weinaug-Katz)
%   rhoL, rhoV - mass densities [kg/m^3];  x, y - cell arrays of mole fractions
%   molarMass  - [kg/mol];                 parachor - one value per component
    [ML, MV, PL, PV] = deal(0);
    for i = 1:numel(molarMass)
        ML = ML + x{i}.*molarMass(i);  MV = MV + y{i}.*molarMass(i);
        PL = PL + x{i}.*parachor(i);   PV = PV + y{i}.*parachor(i);
    end
    s = 1e-6*(PL.*rhoL./ML - PV.*rhoV./MV);                   % mol/m^3 -> mol/cm^3
    sigma = 1e-3*max(s, 0).^4;                                % mN/m -> N/m
end
