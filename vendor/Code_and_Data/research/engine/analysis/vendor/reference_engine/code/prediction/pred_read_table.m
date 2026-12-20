function T=pred_read_table(value)
if istable(value),T=value;else,T=readtable(value,TextType='string');end
if ismember('FamilyID',T.Properties.VariableNames),T.FamilyID=string(T.FamilyID);end
if ismember('CaseID',T.Properties.VariableNames),T.CaseID=string(T.CaseID);end
if ismember('Split',T.Properties.VariableNames),T.Split=string(T.Split);end
end
