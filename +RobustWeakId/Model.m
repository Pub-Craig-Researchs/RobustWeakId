classdef Model
    %MODEL Main class for performing Robust Weak Identification analysis.
    %   Supports arbitrary parameters logic via Grids and CustomResidualFcn.

    properties
        Data (:,1) double
        SignificanceLevel (1,1) double {mustBeInRange(SignificanceLevel,0,1)} = 0.05
        UseParallel (1,1) logical = true

        % Grids: Struct where field names are parameters and values are vectors.
        % e.g. model.Grids.alpha = ..., model.Grids.d = ...
        Grids struct

        % Optional custom function for residual generation.
        % Signature: @(data, params) -> residuals
        % where 'params' is a struct scalar with current grid values.
        CustomResidualFcn function_handle = function_handle.empty
    end

    methods
        function obj = Model(data)
            %MODEL Construct an instance of the class
            arguments
                data double {mustBeNumeric, mustBeVector, mustBeNonempty, mustBeReal}
            end

            % Remove NaNs if present (warn user)
            if any(isnan(data))
                warning('Data contains NaNs. Removing them.');
                data = data(~isnan(data));
            end

            obj.Data = data(:); % Ensure column vector

            % Set default grids (can be overwritten)
            obj.Grids = struct();
            obj.Grids.alpha = [-1:0.01:0.99, 0.99:0.001:1.01];
            obj.Grids.d = -1:0.01:1;
            obj.Grids.beta = 0;
        end

        function results = run(obj)
            %RUN Executes the grid search test over N dimensions.

            gridNames = fieldnames(obj.Grids);
            nParams = length(gridNames);

            if nParams == 0
                error('No grids defined in model.Grids.');
            end

            % Extract grid vectors
            gridVectors = cell(1, nParams);
            gridSizes = zeros(1, nParams);
            for i = 1:nParams
                vec = obj.Grids.(gridNames{i});
                gridVectors{i} = vec(:); % Ensure column vector
                gridSizes(i) = length(vec);
            end

            totalIter = prod(gridSizes);

            % Check parallel pool
            if obj.UseParallel && isempty(gcp('nocreate'))
                parpool;
            end

            % Pre-allocate linear results
            h_lin = nan(totalIter, 1);
            pv_lin = nan(totalIter, 1);
            tstat_lin = nan(totalIter, 1);
            cv_lin = nan(totalIter, 1);

            % Local variables
            localData = obj.Data;
            sl = obj.SignificanceLevel;
            customFcn = obj.CustomResidualFcn;
            hasCustomFcn = ~isempty(customFcn);

            % Note: Helper functions like fracDiff/armaFilter must be on path (in private)
            % or available to workers. Private folders are usually accessible.

            % Parallel Loop over all combinations (linearized)
            if obj.UseParallel
                parfor idx = 1:totalIter
                    [h, pv, tstat, cv] = evalPoint(idx, nParams, gridSizes, gridNames, gridVectors, ...
                        localData, sl, hasCustomFcn, customFcn);
                    h_lin(idx) = h;
                    pv_lin(idx) = pv;
                    tstat_lin(idx) = tstat;
                    cv_lin(idx) = cv;
                end
            else
                for idx = 1:totalIter
                    [h_lin(idx), pv_lin(idx), tstat_lin(idx), cv_lin(idx)] = ...
                        evalPoint(idx, nParams, gridSizes, gridNames, gridVectors, ...
                        localData, sl, hasCustomFcn, customFcn);
                end
            end

            % Reshape results back to N-D array
            if nParams == 1
                resultShape = [gridSizes 1];
            else
                resultShape = gridSizes;
            end

            h = reshape(h_lin, resultShape);
            pv = reshape(pv_lin, resultShape);
            tstat = reshape(tstat_lin, resultShape);
            cv = reshape(cv_lin, resultShape);

            results = RobustWeakId.Results(pv, tstat, cv, logical(h), obj.Grids, sl);
        end
    end
end

function [h, pv, tstat, cv] = evalPoint(idx, nParams, gridSizes, gridNames, gridVectors, data, sl, hasCustomFcn, customFcn)
% Helper function to evaluate a single grid point (linearized index)

% Decode index
currentSub = zeros(1, nParams);

tempIdx = idx - 1;
for k = 1:nParams
    sz = gridSizes(k);
    currentSub(k) = mod(tempIdx, sz) + 1;
    tempIdx = floor(tempIdx / sz);
end

% Construct params struct
currentParams = struct();
for k = 1:nParams
    currentParams.(gridNames{k}) = gridVectors{k}(currentSub(k));
end

et = [];
if hasCustomFcn
    et = customFcn(data, currentParams);
else
    % Default Logic
    val_alpha = 0;
    if isfield(currentParams, 'alpha'), val_alpha = currentParams.alpha; end
    val_beta = 0;
    if isfield(currentParams, 'beta'), val_beta = currentParams.beta; end
    val_d = 0;
    if isfield(currentParams, 'd'), val_d = currentParams.d; end

    % Calculate residuals (No optimization pre-calc here)
    dx = fracDiff(data, val_d);
    et = armaFilter(dx, val_alpha, val_beta);
end

[h, pv, tstat, cv] = acTest(et, sl);
end
