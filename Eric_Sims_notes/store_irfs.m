function S = store_irfs(irfs, shock_list, panels, T_irf)
% STORE_IRFS  Copy Dynare's oo_.irfs and fill in IRFs that Dynare dropped.
%
%   S = store_irfs(oo_.irfs, shock_list, panels, T_irf)
%
% Dynare does not store IRFs that are numerically zero (for example a tax rate
% after a G shock in fiscal_model = 1). This function returns a copy of irfs in
% which every IRF the plots need exists, with missing ones set to zeros(1,T_irf).
%
% Inputs (as defined in fiscal.mod):
%   irfs        oo_.irfs after a stoch_simul call
%   shock_list  cell array {shock, first-panel variable, title}, one row per shock
%   panels      cell array {variable, title}, one row per panel; the first row is a
%               placeholder that is replaced by the shocked variable of each shock
%   T_irf       IRF horizon

S = irfs;
for js = 1:size(shock_list, 1)
    shock = shock_list{js, 1};
    for jp = 1:size(panels, 1)
        if jp == 1
            var_name = shock_list{js, 2};   % shocked variable (G, tau_n or tau_k)
        else
            var_name = panels{jp, 1};
        end
        field = [var_name '_' shock];
        if ~isfield(S, field)
            S.(field) = zeros(1, T_irf);
        end
    end
end
end
