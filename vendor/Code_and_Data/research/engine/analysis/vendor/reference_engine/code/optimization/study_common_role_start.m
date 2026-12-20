function [ids, metadata] = study_common_role_start(model, sections, startType, roleIDs)



if nargin<4, roleIDs=[]; end
names=["commonRoleSmall","commonRoleMid","commonRoleLarge"];
fractions=[.25 .15;.50 .35;.80 .65];
index=find(strcmpi(string(startType),names),1);
if isempty(index),error('Sizing:InvalidStartType','Unknown common role start.');end
if isempty(roleIDs)
    roleIDs=1+round(fractions(index,:)*(height(sections)-1));
else
    validateattributes(roleIDs,{'numeric'},{'vector','numel',2,'integer','>=',1,'<=',height(sections)});
    roleIDs=roleIDs(:).';
end
ids=repmat(roleIDs(2),height(model.Groups),1);
ids(model.Groups.MemberClass==1)=roleIDs(1);
metadata=struct('StartType',names(index),'RoleNames',["leg","other"], ...
    'RankFractions',fractions(index,:),'RoleSectionIDs',roleIDs, ...
    'CatalogueSize',height(sections),'RoleD_mm',sections.D_mm(roleIDs).', ...
    'RoleT_mm',sections.T_mm(roleIDs).','UsedLegacySections',false);
end
