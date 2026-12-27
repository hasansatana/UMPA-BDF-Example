function buildReceiver
% Compile locally for the active architecture and MATLAB installation.
root = fileparts(mfilename('fullpath'));
clear umpaCore_mex
mex('-R2018a','-output','umpaCore_mex','-outdir',root,fullfile(root,'umpaCore.cpp'));
rehash
end
