function [powersLOS powersRICE AWNtotalsLOS AWNtotalsRICE refs] ...
	 = plotautocovarianceandAWNandpow()
  ## Simulate and plot the total interference power and the corresponding interference waveform as the LEO BS moves. Furthermore, 
  ## an autocovariance estimate is embedded in the code. Requires the 
  ## Octave  signal  processing and statistics packages:
  ## https://packages.octave.org
  ## Output:
  ## powersLOS: A vector of the powers in the LoS channel
  ## powersRICE: A vector of the powers in the Rician channel
  ## AWNtotalsLOS: A vector of the interference waveform in the LoS channel
  ## AWNtotalsRICE: A vector of the waveform in the Rician channel 
  
  ## tkappa (tildekappa) implicitly encompasses the terrestrial
  ## interferer density, LEO BS altitude, beamwidth, and elevation angle. 
  ## kappa = log(2) * tildekappa is the average number of transmitters
  ## inside the -3 dB power footprint---further information in the thesis
  tkappa = 1;
  fc = 1 * 10 ^ 6 # Carrier frequency (affects only the coherence time)
  cohtime =  4 * pi * 10 ^ 5 / (5 * fc) # Coherence time (s) (tau_c)
  orbitalspeed = 7.4 * 10 ^ 3; # The LEO BS orbital speed
  h = 200 * 10 ^ 3; # The LEO BS altitude
  ## The constant D_{h, epsilon, varphi} for epsilon = 90 deg and
  ## varphi = 1.6 degrees
  dd = 1 / (h ^ 2 * deg2rad(1.6) ^ 2);
  ## Limit the number of fading blocks, set to frac1 = 1 for more accurate
  ## autocovariance estimate
  frac1 = 1 / 100; 
  ## The number of fading blocks is defined such that the LEO BS does not
  ## move outside the rectangular area in planarHPPrefs(.)
  a = 3 * 10 ^ 6; scaling = sqrt(a / dd); # Scales the PPP region [-0.5 0.5] ^ 2
  fadingblocksN = ceil(frac1 * (scaling / orbitalspeed) / cohtime)
  symbolN = 1; # Symbol length 
  ## Number of samples per fading block (must have symbolN as a factor). 
  ## Each transmitter is in the same block (with independent fading gains)
  signallength = 10 * symbolN;  % Independent symbols per a block x symbolN
  K = 1; # The Rice-K fading parameter. K = -1 for a LoS channel
  ## Generate a Rice-K distribution of normalized power
  if(K == -1)
    fadingmean = 1;
    fadingvar = 0;
  else
    fadingmean = 1; # The mean of the power fading gain
    fadingvar = (1 + 2 * K) / (1 + K) ^ 2; # The variance of fading gain 
  endif  
  tic
  ## Simulate the signals
  [powersLOS powersRICE AWNtotalsLOS AWNtotalsRICE refs] = ... 
    condAWN(tkappa, fadingblocksN, frac1 / fadingblocksN, ...
	    signallength, symbolN, K);
  toc
  
  ## Numerically estimate the autocovariance functions
  [autocovarianceLoS, lag] = ... # The autocovariance in LoS channel
    xcov(powersLOS, 'biased');
  [autocovarianceRICE, lag] = ... # The autocovariance in Rice channel
    xcov(powersRICE, 'biased');

  ## Modulate the samples into an analog signal
  frac2 = 1 / 1; # Limit the length of the modulated signal
  T = 0 : 0.01 : frac2 * fadingblocksN * signallength;
  xbRICE = digitaltoanalog(T, AWNtotalsRICE(1:frac2 * fadingblocksN ...
					      * signallength)');
  xbLOS = digitaltoanalog(T, AWNtotalsLOS(1:frac2 * fadingblocksN ...
					    * signallength)');  
  T1 = linspace(0, fadingblocksN * cohtime, length(powersLOS));
  T2 = linspace(0, frac2 * fadingblocksN * cohtime, length(T));

  figure;
  hold on;
  ## Plot the Rice channel power
  plot(T1, powersRICE', 'linewidth', 3);
  ## Plot the LoS channel power
  plot(T1, powersLOS', 'linewidth', 3);
  title('Interference power',...
	'fontname', 'DejaVu Serif');
  legend("Rice-1 channel", ...
	 "LoS channel",...
	 'fontname', 'DejaVu Serif');
  xlabel("time (s)", 'fontname', 'DejaVu Serif');
  ylabel("Power (non-dimensional)",...
	 'fontname', 'DejaVu Serif');
  set(gca, 'fontsize', 8);
  grid on;
  axis([0 50 0 5.0]);
  hold off;

  figure;
  ## plot(T2,xbLOS, 'linewidth',2) 
  hold on;
  ## Plot the analog Rician response waveform
  plot(T2, xbRICE, 'linewidth', 2) 
    title('Interference',...
	'fontname', 'DejaVu Serif');
  legend('AWN total interference waveform',...
	 'fontname','DejaVu Serif')
  xlabel('time (s)', 'fontname', 'DejaVu Serif');
  ylabel("Amplitude (non-dimensional)",...
	   'fontname', 'DejaVu Serif');
  set(gca, 'fontsize', 8);
  axis([0 50 -5.0 5.0]);
  grid on;
  hold off;

  ## Plot the theoretical and simulated autocovariance functions 
  ## for the Rice channel
  figure;
  hold on;
  plot(lag * cohtime, autocovarianceRICE, '-s', 'linewidth',3);
  ## plot(scaledtimelags, autocovarianceLoS, '-s','linewidth',3);
  axis([-5 5 0 1.0]);
  tau = lag * cohtime;
  
  ## The theoretical autocorrelation function
  y1 = tkappa / 2 ... # The LoS covariance component
   	 * exp(-orbitalspeed ^ 2 * dd * tau .^ 2 / 2);
  ## Define the triangular fading autocovariance function
  triangr = tkappa / 2 * fadingvar * (cohtime - tau(tau >= 0)) ...
   	    / cohtime .* (abs(tau(tau >= 0)) < cohtime) ...
	    .* exp(-dd * (orbitalspeed * tau(tau >= 0)) .^ 2 / 2);
  triangl = flip(triangr); # L.h.s. triangle
  ## Plot the autocovariance function
  plot(tau(tau <= 0), (triangl ... # Plot the left side of the triangle
		       + y1(tau <= 0)), 'linewidth', 3, 'color', 'b');
  plot(tau(tau >= 0), (triangr ...  # Plot the right side of the triangle
		      + y1(tau >= 0)), 'linewidth', 3, 'color', 'b');
  xlabel('time lag (s)', 'fontname', 'DejaVu Serif');
  string = 'Rice-1 channel';
  title(string, 'fontname', 'DejaVu Serif');
  set(gca, 'fontsize', 8);
  legend('Simulated autocovariance', 'Theory', 'fontname', 'DejaVu Serif');
  grid on;
  hold off;
endfunction

function [powersLOS powersRICE AWNtotalsLOS AWNtotalsRICE refs] ...
	 = condAWN(tkappa, fadingblocksN, cohtime, signallength, ...
		   symbolN, K)
  a = 3 * 10 ^ 6; # Scaling for the PPP sampling region [-0.505, 0.505] ^ 2
  ## Initialize the memory for the waveform vector
  AWNtotalsLOS = zeros(fadingblocksN, signallength / symbolN); 
  AWNtotalsRICE = zeros(fadingblocksN, signallength / symbolN);
  ## Initialize the fading gains for the LoS and Rician channels
  powersLOS = zeros(fadingblocksN, 1);
  powersRICE = zeros(fadingblocksN, 1);  
  refs = planarHPPrefs(tkappa * a / pi); # The Earth transmitter locations
  refs = [refs(1, :) - 0.5; refs(2, :)];
  for iii = 1:fadingblocksN
    if(mod(iii, 250) == 0) # Observe the progression
      disp([num2str(iii), "/", num2str(fadingblocksN)]);
    end
    [ithpowersLOS ithpowersRICE ithAWNsLOS ithAWNsRice] = ...
      nthpowersandAWNs(iii, refs, cohtime, signallength / symbolN, K, ...
		     tkappa);
    powersRICE(iii) = ithpowersRICE; # Rice power
    powersLOS(iii) = ithpowersLOS; # LoS power
    AWNtotalsLOS(iii, 1:signallength / symbolN) = ithAWNsLOS;
    AWNtotalsRICE(iii, 1:signallength / symbolN) = ithAWNsRice;
  end
  ## Power gains 
  powersLOS = powersLOS'(:);
  powersRICE = powersRICE'(:);
  powersLOS = repmat(powersLOS', signallength, 1)(:);
  powersRICE = repmat(powersRICE', signallength, 1)(:);
  ## The aggregate AWN signals in a vector
  AWNtotalsLOS = AWNtotalsLOS'(:);
  AWNtotalsRICE = AWNtotalsRICE'(:);
  ## The signals are constant within each symbol, so duplicate the vectors
  AWNtotalsLOS = repmat(AWNtotalsLOS', symbolN, 1)(:); 
  AWNtotalsRICE = repmat(AWNtotalsRICE', symbolN, 1)(:);
endfunction

## Modulate the given digital samples to an analog signal 
function xb = digitaltoanalog(T, digitalsignal)
  xb = zeros(0, length(T)); 
  iii = 1;
  for t = T
    xb(iii) = ... # Modulated analog signal value at t
	sum(digitalsignal .* sinc(t - (0:length(digitalsignal) - 1)));
    iii = iii + 1;
  end
endfunction

## Locations of the interferers
function refs = planarHPPrefs(density)
  yMin = -0.505; yMax = 0.505; # Scaled dimensions of the rectangle
  xMin = -0.505; xMax = 0.505;
  xDelta = xMax - xMin; yDelta = yMax - yMin; # Rectangle side length
  ## Number of points in the area is a Poisson variable of the given
  ## density
  numbPoints = poissrnd(density + density * (1.01 * 1.01 - 1));    
  ## Pick points from uniform distribution
  x = xDelta * (rand(numbPoints, 1)) + xMin;    
  ## Map referencepoints to geographical coordinates
  y = yDelta * (rand(numbPoints, 1)) + yMin; 
  refs = [x'; y'];  
endfunction

## Derive the powers and the interference waveforms at nth fading block
function [nthpowersLOS nthpowersRICE nthAWNsLOS nthAWNsRICE] ...
	 = nthpowersandAWNs(n, refs, cohtime, signallength, K, tkappa)
  ## Move refs by n steps. NOTE that "cohtime" is here for scaling reasons
  ## cohtime = 1 / fadingblocksN !!
  refs = [refs(1, :) + n * cohtime; refs(2, :)]; 
  GPrefs = GP(refs); # Interferer locations
  ## Determine the amplitude fading parameters for normalized power fading
  s = sqrt(K / (1 + K)); # Noncentrality parameter
  sigma = sqrt(1 / (2 * (1 + K))); # Scale parameter
  if K == 0 # Rayleigh fading case
    fadings = raylrnd(sigma, 1, length(GPrefs));
  elseif K == -1 # LoS case
    fadings = 1;
  else # Else, Rician samples (for some reason, ricernd can not handle s==0)
    fadings = ricernd(s, sigma, 1, length(GPrefs));
  endif
  nthpowersRICE = sum(GPrefs .* fadings .^ 2); # Interference power
  nthpowersLOS = sum(GPrefs);
  
  ## Simulate the AWGN waveform samples in each block
  signals = normrnd(0, 1, signallength, length(GPrefs));
  ## Alternatively, simulate binary white noise samples:
  ##  signals = ...
  ##  discrete_rnd([-1, 1], [0.5,0.5], signallength, length(GPrefs));
  nthAWNsRICE = ...
    sum((sqrt(GPrefs) .* signals .* fadings)')'; # Rice-K interference
  nthAWNsLOS = sum((sqrt(GPrefs) .* signals)')'; # The LoS interference
endfunction

## Produces a realization of the GP and sum the signals given refs
function GPrefs = GP(refs)
  a = 3 * 10 ^ 6; # A scaling factor corresponding to refs in [-0.5 0.5] ^ 2
  GPrefs = exp(-a * norm(refs, 2, "cols") .^ 2);
endfunction
