function [nNf] = trapping_LIN_GOK(time,temp,kparams)

%%% Extract parameters
ddot = kparams.natDdot(1);
s = 10.^kparams.s10(1);
E = kparams.Et(1);
b = kparams.GOK_b(1);

%%% Define constants
kb = 8.617343e-5;                                                           % Boltzmann constant [eV/K]
magic_ratio = ddot;
Ma = 1e6*365.25*24*3600;                                                    % 1 [Myr] in [s]
nstep = length(time);
dt = ((max(time)-min(time))/(nstep-1))*Ma;                                  % time step in [s]
T = temp+273.15;

%%% Compute Dose (called nN) for the random Tt path (Euler integration method)
nN=zeros(1,nstep);

for i=2:nstep

    %%% Compute inv_tauth for the current time step
    inv_tauth = s*exp(-E/(kb*T(i-1)));

    %%% Compute xkd and xk for the current time step
    xkd = -b*inv_tauth.*(nN(i-1)).^(b-1);
    xk = magic_ratio-inv_tauth.*(nN(i-1)).^b;

    nN(i) = nN(i-1)+dt*xk./(1-dt*xkd);

end

nNf = nN;