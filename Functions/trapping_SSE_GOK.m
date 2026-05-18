function [nNf] = trapping_SSE_GOK(time,temp,kparams)


%%% Extract parameters
ddot = kparams.natDdot(1);
D0 = kparams.D0(1);
s = 10.^kparams.s10(1);
b = kparams.GOK_b(1);
E = kparams.Et(1);
a = 1;

%%% Define constants
kb = 8.617343e-5;                                                           % Boltzmann constant [eV/K]
magic_ratio = ddot/D0;
Ma = 1e6*365.25*24*3600;                                                    % 1 [Myr] in [s]
nstep = length(time);
dt = ((max(time)-min(time))/(nstep-1))*Ma;                                  % time step in [s]
T = temp+273.15;

%%% Computes nN for the random Tt path (Euler integration method)
nN=zeros(1,nstep);

for i=2:nstep
    inv_tauth = s*exp(-E/(kb*(T(i-1))));

    xkd = -a*magic_ratio*(1-nN(i-1)).^(a-1)-b*inv_tauth*nN(i-1).^(b-1);
    xk = magic_ratio*(1-nN(i-1)).^a-inv_tauth.*nN(i-1).^b;

    nN(i) = nN(i-1)+dt*xk./(1-dt*xkd);
end

nNf = nN;