function P = defaultParachors(molarMass)
%Approximate parachors from molar mass [kg/mol]
%   C1-C6: Weinaug-Katz values for normal alkanes, interpolated in molar mass.
%   C7+  : Firoozabadi et al. (1988), P = -11.4 + 3.23*M - 0.0022*M^2 (M in g/mol).
%   CO2 is recognised by its molar mass. IFT depends on the fourth power of
%   these values, so use measured or tuned parachors when you have them.
    m = molarMass(:)'*1000;
    P = interp1([16.043 30.07 44.097 58.123 72.15 86.177], [77.0 108.0 150.3 189.9 231.5 271.0], m, 'linear', 'extrap');
    heavy = m > 90;  P(heavy) = -11.4 + 3.23*m(heavy) - 0.0022*m(heavy).^2;
    P(abs(m - 44.01) < 0.02) = 78.0;
end
