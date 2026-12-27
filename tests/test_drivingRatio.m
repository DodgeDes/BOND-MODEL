Nb = [2.1e-6; 2.9e-6; 3.7e-6]; Nc = [4.5e-4; 5.1e-5; 3.7e-5]; Nt = 2*Nc; b = Nb/3e-6; c = Nc/6e-5; t = 1e-12;
assert(all(abs(drivingRatio(Nb,Nc,[]) - max(b,c)) < t));                     % default = larger
assert(all(abs(drivingRatio(Nb,Nc,[],'rule','sum') - (b+c)) < t));
assert(all(abs(drivingRatio(Nb,[],[],'rule','bond') - b) < t) && all(abs(drivingRatio([],Nc,[],'rule','capillary') - c) < t));
assert(all(abs(drivingRatio([],[],Nt,'rule','pope') - 2*c) < t) && drivingRatio([],[],[],'rule','none') == 0);
assert(all(abs(drivingRatio(Nb,Nc,[],'NcRef',3e-5) - max(b,2*c)) < t));
[o1,g1] = condensateRelPerm(.2,.8,drivingRatio(Nb(2),Nc(2),[]),'tau',4);     % both below 1: no effect
assert(o1 == 0 && abs(g1-.64) < t);
[o2,~] = condensateRelPerm(.2,.8,drivingRatio(Nb(2),Nc(2),[],'rule','sum'),'tau',4); assert(o2 > 0);
fprintf('RATIO CHECKS PASSED\n');
