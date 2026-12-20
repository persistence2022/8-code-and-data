function [massKg, groupMassKg, groupLength_mm] = ...
    lt_compute_mass(model, sections, sectionID, material)


nGroup = height(model.Groups);
if ismember('TotalMemberLength_mm', model.Groups.Properties.VariableNames)
    groupLength_mm = model.Groups.TotalMemberLength_mm;
else
    groupLength_mm = accumarray(model.Elements.GroupID, ...
        model.Elements.Length_mm, [nGroup, 1], @sum, 0);
end
area = sections.Area_mm2(sectionID);
groupMassKg = material.Density .* area .* groupLength_mm;
massKg = sum(groupMassKg);

end
