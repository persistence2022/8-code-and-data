function pred_validate_families(T)
assert(all(strlength(string(T.FamilyID))>0),'Prediction:MissingFamily','Missing family label.');
families=unique(T.FamilyID);
for i=1:numel(families)
 F=T(T.FamilyID==families(i),:);
 assert(height(unique(F(:,{'Edge','Nseg','Db_mm','Split'})))==1, ...
  'Prediction:FamilyDefinition','All eta variants of a family require one base geometry and split.');
end
G=unique(T(:,{'FamilyID','Edge','Nseg','Db_mm'}));
for i=1:height(G)
 duplicate=G.Edge==G.Edge(i)&G.Nseg==G.Nseg(i)&G.Db_mm==G.Db_mm(i);
 assert(sum(duplicate)==1,'Prediction:AliasedFamily','One base geometry cannot have different family labels.');
end
end
