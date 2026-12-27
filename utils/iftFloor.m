function sigma = iftFloor(sigma)
%Keep interfacial tension above 1e-8 N/m so the numbers stay finite
%   At this value every rule already gives fully miscible flow.
    sigma = max(sigma, 1e-8);
end
