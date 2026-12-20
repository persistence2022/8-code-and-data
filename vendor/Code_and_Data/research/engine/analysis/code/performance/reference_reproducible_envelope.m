function [envelope,audit]=reference_reproducible_envelope(model,sections,ids,cfg,mode,backend)





if nargin<5,mode='full';end
if nargin<6,backend='reuse';end
callerState=rng;
restore=onCleanup(@()rng(callerState));
rng(0,'twister');
switch lower(char(backend))
 case 'reuse'
  [envelope,audit]=reference_analyze_envelope_reuse(model,sections,ids,cfg,mode);
 case 'baseline'
  envelope=lt_analyze_envelope(model,sections,ids,cfg,mode);
  audit=struct('CacheHit',false,'Reason','independent-baseline', ...
   'KeySeconds',0,'FatigueSeconds',NaN);
 otherwise
  error('Response:EnvelopeBackend','Backend must be reuse or baseline.');
end
audit.RNGRule=struct('Generator','twister','Seed',0, ...
 'Policy','restore exact caller state using onCleanup on normal and error exits', ...
 'Purpose','reproducible randomized condest diagnostic');
end
