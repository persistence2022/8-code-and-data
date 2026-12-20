function root=core_setup_paths(stageRoot)
root=fullfile(stageRoot,'vendor','Code_and_Data');assert(isfolder(root),'study:MissingInternalVendor','The local mechanics library is required.');
addpath(fullfile(stageRoot,'code','mass'),fullfile(stageRoot,'code','mechanics'),fullfile(root,'code'),fullfile(root,'research_extension','code'),fullfile(root,'research','engine','analysis','code'));reference_paths();
assert(startsWith(which('beam_prepare'),root),'study:WrongVendorPath','The beam preparation function must resolve inside this package.');
end
