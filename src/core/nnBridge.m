function ctx = nnBridge(weights, base)
% nnBridge  Load a learned predictor (N track) into the in-process Python.
%
%   ctx = nnBridge('ml\runs\fold_I1_b16.pt', 16)
%
%   Uses the interpreter pyenv points at (matlab_torch: Python 3.11, torch CPU).
%   Returns the module handle, the key under which the weights are held, the
%   SHA-256 of the weight file and the torch version -- all three go into the
%   run's provenance, because a learned predictor is only reproducible together
%   with the exact weights and library version that produced it.

mlDir = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'ml');
insert(py.sys.path, int32(0), mlDir);
mod = py.importlib.import_module('bridge');
parts = split(string(mod.load(weights, int32(base))), '|');
ctx = struct('mod', mod, 'key', char(parts(1)), 'sha256', char(parts(2)), ...
             'torch', char(parts(3)), 'weights', weights, 'base', base);
end
