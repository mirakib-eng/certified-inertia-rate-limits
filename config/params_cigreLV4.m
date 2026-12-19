function P = params_cigreLV4()
%PARAMS_CIGRELV4  CIGRE LV residential feeder with 4 grid-forming inverters
%   (R11, R15, R16, R18). Run with opts.caseName = 'cigreLV4'.
%   Needs much more time and memory than the 3-inverter case (params_cigreLV).
P = params_cigreLV(4);
end
