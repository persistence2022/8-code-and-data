function sets=pred_feature_sets()
g=["Edge","Nseg","Db_mm","Eta"];
b=["LBCatalogueMargin","LBContinuousMargin","OtherLBShareDifference","LogCatalogueInflationMean"];
v=["GravityBendingMean","GravityBendingDifference","CompressionEulerMean","CompressionEulerDifference"];
sets=struct('Name',{"geometry","lowerbound","geometry_lowerbound","geometry_lowerbound_gravity_stability"}, ...
 'Columns',{g,b,[g b],[g b v]});
end
