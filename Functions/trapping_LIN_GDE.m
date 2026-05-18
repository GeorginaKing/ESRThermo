function [nNf] = trapping_LIN_GDE(time,temp,kparams)

%%% Extract parameters
ddot = kparams.natDdot(1); 
s = 10.^kparams.s10(1);
Et = kparams.Et(1);
sigmaEt = kparams.sigmaEt(1);

%%% Define constants
kb = 8.617343e-5;                                                           % Boltzmann constant [eV/K]
magic_ratio = ddot;
Ma = 1e6*365.25*24*3600;                                                    % 1 [Myr] in [s]
nstep = length(time);
dt = ((max(time)-min(time))/(nstep-1))*Ma;                                  % time step in [s]
T = (temp+273.15)';

%%% Create variables for GDE model Lambert et al. (submitted)
Ea=(5/nstep):(5/nstep):5;
nEa=length(Ea);
pEa = exp(-0.5*((Ea-Et)./sigmaEt).^2)/(sigmaEt*sqrt(2*pi));
npEa = sum(pEa);

%%% Computes Dose (called nN) for the random Tt path (Euler integration method)
nN = zeros(nEa,nstep);
nNf = zeros(1,nstep);

%%% Loop through the time steps
for i=2:nstep

    %%% Compute inv_tauth for the current time step (nEa x nstep)
	inv_tauth = (s*exp(-(Ea)'./(kb.*T(i-1))))*ones(1,nstep);

    xkd(:,i) = -1*inv_tauth(:,i-1).*nN(:,i-1).^(1-1);
    xk(:,i) = magic_ratio-inv_tauth(:,i-1).*(nN(:,i-1));

	nN(:,i) = nN(:,i-1)+dt*xk(:,i-1)./(1-dt.*xkd(:,i-1));
	nNf(i) = pEa*nN(:,i);
    
end

%%% Normalize nNf by the sum of the probabilities of Ea
nNf = nNf./npEa;