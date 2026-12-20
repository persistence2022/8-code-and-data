function [envelope,audit]=reference_analyze_envelope_reuse(model,sections,ids,cfg,mode)







if nargin<5,mode='full';end
persistent stored
audit=struct('Schema','fatigue-response','CacheHit',false,'Reason','fatigue-not-requested', ...
 'Eligibility','PermanentMeanModel=none and unchanged complete normalized input payload', ...
 'KeySeconds',0,'FatigueSeconds',0,'SourceFileSHA256',strings(0,1),'MarkovSHA256','', ...
 'InputFileSHA256',struct('Path',{},'SHA256',{}));
envelope=reference_analyze_envelope_kernel(model,sections,ids,cfg,mode,@fatigueCallback);
 function fatigue=fatigueCallback(m,system,s,sectionIDs,configuration,angles)
  options=lt_fatigue_options(configuration.Fatigue);
  if ~strcmp(options.PermanentMeanModel,'none')
   audit.Reason='ineligible-permanent-mean';t=tic;
   fatigue=lt_fatigue_envelope(m,system,s,sectionIDs,configuration,angles);
   audit.FatigueSeconds=toc(t);return;
  end
  t=tic;identity=reference_fatigue_cache_identity(m,s,sectionIDs,configuration);audit.KeySeconds=toc(t);
  audit.SourceFileSHA256=identity.SourceFileSHA256;audit.MarkovSHA256=identity.MarkovSHA256;
  audit.InputFileSHA256=identity.InputFileSHA256;
  if ~isempty(stored) && isequaln(identity,stored.Identity)
   fatigue=stored.Fatigue;audit.CacheHit=true;audit.Reason='exact-identity-match';return;
  end
  if isempty(stored),audit.Reason='empty-cache';
  elseif ~isequaln(identity.SourceFileSHA256,stored.Identity.SourceFileSHA256),audit.Reason='source-content-changed';
  elseif ~strcmp(identity.MarkovSHA256,stored.Identity.MarkovSHA256),audit.Reason='markov-content-changed';
  elseif ~isequaln(identity.InputFileSHA256,stored.Identity.InputFileSHA256),audit.Reason='other-input-content-changed';
  elseif ~isequaln(identity.Model,stored.Identity.Model),audit.Reason='model-changed';
  elseif ~isequaln(identity.Sections,stored.Identity.Sections)||~isequaln(identity.SectionIDs,stored.Identity.SectionIDs),audit.Reason='sections-changed';
  else,audit.Reason='configuration-changed';end
  t=tic;fatigue=lt_fatigue_envelope(m,system,s,sectionIDs,configuration,angles);audit.FatigueSeconds=toc(t);
  t=tic;after=reference_fatigue_cache_identity(m,s,sectionIDs,configuration);audit.KeySeconds=audit.KeySeconds+toc(t);
  assert(isequaln(identity,after),'Response:InputsChangedDuringFatigue','Inputs or source changed during fatigue computation.');
  stored=struct('Identity',identity,'Fatigue',fatigue);
 end
end
