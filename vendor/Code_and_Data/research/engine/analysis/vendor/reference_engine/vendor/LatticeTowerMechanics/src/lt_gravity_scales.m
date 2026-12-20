function [axial, transverse] = lt_gravity_scales(loadOptions)



if nargin==0 || isempty(loadOptions), loadOptions=struct(); end
if ~isstruct(loadOptions) || ~isscalar(loadOptions)
    error('LatticeTowerMechanics:InvalidGravityScales','Load options must be a scalar struct.');
end
axial=1; transverse=1;
if isfield(loadOptions,'GravityAxialScale'), axial=loadOptions.GravityAxialScale; end
if isfield(loadOptions,'GravityTransverseScale'), transverse=loadOptions.GravityTransverseScale; end
validateattributes(axial,{'numeric'},{'real','scalar','finite','nonnegative'}, ...
    mfilename,'GravityAxialScale');
validateattributes(transverse,{'numeric'},{'real','scalar','finite','nonnegative'}, ...
    mfilename,'GravityTransverseScale');
axial=double(axial); transverse=double(transverse);
end
