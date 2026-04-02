classdef Results
    %RESULTS Stores and visualizes the results of the Robust Weak Identification test.

    properties
        PValues double
        QStats double
        CriticalValues double
        Hypothesis logical
        Grids struct % Structure of grid vectors for each parameter
        GridNames cell % Names of the parameters
        SignificanceLevel double
    end

    methods
        function obj = Results(pValues, qStats, cValues, hypothesis, grids, sl)
            obj.PValues = pValues;
            obj.QStats = qStats;
            obj.CriticalValues = cValues;
            obj.Hypothesis = hypothesis;
            obj.Grids = grids;
            obj.GridNames = fieldnames(grids);
            obj.SignificanceLevel = sl;
        end

        function plot(obj, ax, dims)
            %PLOT Visualizes the confidence region.
            %   plot(obj) plots the first 2 or 3 non-singleton dimensions.
            %   plot(obj, ax) plots into specified axes.
            %   plot(obj, [], dims) plots specific dimensions (vector of indices).
            %   plot(obj, ax, dims) combined.
            %
            %   Supports 2D (scatter) and 3D (scatter3) plotting.

            % Argument handling
            if nargin < 2, ax = []; end
            if nargin < 3, dims = []; end

            % Handle cases where ax is actually dims (user skipped ax)
            if isnumeric(ax) && ~isempty(ax) && ~isgraphics(ax)
                dims = ax;
                ax = [];
            end

            if isempty(ax)
                figure;
                ax = gca;
            else
                if ~isvalid(ax)
                    error('Invalid axes handle provided.');
                end
                axes(ax);
            end

            % Identify the non-rejection region (pv > SL)
            mask = obj.PValues > obj.SignificanceLevel;

            % Default dimensions
            nd = ndims(mask);
            if isempty(dims)
                % Refine default: Find first 2 or 3 non-singleton dimensions.
                sz = size(mask);
                nonSingle = find(sz > 1);
                if length(nonSingle) >= 3
                    dims = nonSingle(1:3);
                elseif length(nonSingle) == 2
                    dims = nonSingle(1:2);
                elseif length(nonSingle) == 1
                    % 1D plot? Plot as 2D with the second dimension being constant.
                    dims = [nonSingle(1) nonSingle(1)];
                else % All dimensions are singleton or no dimensions
                    error('No non-singleton dimensions to plot.');
                end
            end

            if length(dims) < 2 || length(dims) > 3
                error('Plotting supported for 2 or 3 dimensions only.');
            end

            nonRejectionCount = sum(mask(:));
            if nonRejectionCount == 0
                fprintf('Empty confidence set (no points with p > %.2f).\n', obj.SignificanceLevel);
                title(ax, sprintf('Empty Confidence Set (SL=%.2f)', obj.SignificanceLevel));
                return;
            end

            % Project onto specified dimensions
            % We want to keep dimensions in 'dims' and collapse others.

            dimsToCollapse = setdiff(1:nd, dims);
            projMask = mask;
            for d = sort(dimsToCollapse, 'descend')
                projMask = any(projMask, d);
            end

            % Now projMask has non-singleton sizes only at 'dims' (roughly, but struct order matters)
            % Actually, 'any' reduces dimension size to 1 for the collapsed dimensions.

            ind = find(projMask);

            % Convert linear index to subscripts for the FULL original size
            % (since we kept the singleton dims in place, just values are 0 or 1)
            % Use correct size vector where collapsed dims are 1
            sz = size(mask);
            sz(dimsToCollapse) = 1;

            [sub{1:nd}] = ind2sub(sz, ind);

            names = obj.GridNames;

            if length(dims) == 2
                d1 = dims(1);
                d2 = dims(2);

                vals1 = obj.Grids.(names{d1});
                vals2 = obj.Grids.(names{d2});

                % sub{d1} are indices into vals1
                scatterPoints1 = vals1(sub{d1});
                scatterPoints2 = vals2(sub{d2});

                scatter(ax, scatterPoints1, scatterPoints2, 10, [0.5 0.5 0.5], 'filled');
                xlabel(ax, names{d1});
                ylabel(ax, names{d2});

                xlim(ax, [min(vals1), max(vals1)]);
                ylim(ax, [min(vals2), max(vals2)]);

            elseif length(dims) == 3
                d1 = dims(1);
                d2 = dims(2);
                d3 = dims(3);

                vals1 = obj.Grids.(names{d1});
                vals2 = obj.Grids.(names{d2});
                vals3 = obj.Grids.(names{d3});

                sp1 = vals1(sub{d1});
                sp2 = vals2(sub{d2});
                sp3 = vals3(sub{d3});

                scatter3(ax, sp1, sp2, sp3, 10, [0.5 0.5 0.5], 'filled');
                xlabel(ax, names{d1});
                ylabel(ax, names{d2});
                zlabel(ax, names{d3});

                xlim(ax, [min(vals1), max(vals1)]);
                ylim(ax, [min(vals2), max(vals2)]);
                zlim(ax, [min(vals3), max(vals3)]);
                view(ax, 3);
            end

            grid(ax, 'on');
            title(ax, sprintf('Joint Confidence Set (Projected) SL=%.2f', obj.SignificanceLevel));
        end

        function summary(obj)
            %SUMMARY Prints summary statistics of the confidence set.
            mask = obj.PValues > obj.SignificanceLevel;

            if ~any(mask(:))
                fprintf('Confidence set is empty.\n');
                return;
            end

            fprintf('Confidence Set Summary (SL=%.2f):\n', obj.SignificanceLevel);

            names = obj.GridNames;
            nParams = length(names);

            % For each parameter, find the range of values included in the set
            % (Union over all other parameters)

            for i = 1:nParams
                % Project mask onto dimension i
                % Dimensions to collapse: all except i
                dimsToCollapse = setdiff(1:max(ndims(mask), nParams), i);

                if isempty(dimsToCollapse)
                    projMask = mask;
                else
                    projMask = mask;
                    for d = sort(dimsToCollapse, 'descend')
                        projMask = any(projMask, d);
                    end
                end

                % projMask is now a vector (or should be) corresponding to dim i
                validIndices = find(projMask);
                currentGrid = obj.Grids.(names{i});

                % Ensure grid is sorted for interval detection
                [sortedGrid, sortIdx] = sort(currentGrid(:));

                % Map validIndices to the sorted grid
                % projMask corresponds to original grid order.
                % sortIdx maps sorted position -> original position
                % We want mask in sorted order.
                sortedMask = projMask(sortIdx);

                validSortedIndices = find(sortedMask);

                if isempty(validSortedIndices)
                    fprintf('  %s range: [Empty]\n', names{i});
                else
                    if length(validSortedIndices) == 1
                        fprintf('  %s range: [%g] (Single point)\n', names{i}, sortedGrid(validSortedIndices));
                    else
                        % Detect breaks in indices
                        breaks = find(diff(validSortedIndices) > 1);

                        intervalsStr = "";
                        startIdx = 1;

                        for b = 1:(length(breaks)+1)
                            if b <= length(breaks)
                                endIdx = breaks(b);
                            else
                                endIdx = length(validSortedIndices);
                            end

                            valStart = sortedGrid(validSortedIndices(startIdx));
                            valEnd = sortedGrid(validSortedIndices(endIdx));

                            if startIdx == endIdx
                                segStr = sprintf('[%g]', valStart);
                            else
                                segStr = sprintf('[%g, %g]', valStart, valEnd);
                            end

                            if intervalsStr == ""
                                intervalsStr = segStr;
                            else
                                intervalsStr = intervalsStr + " U " + segStr;
                            end

                            startIdx = endIdx + 1;
                        end

                        fprintf('  %s range: %s\n', names{i}, intervalsStr);
                    end
                end
            end
        end
    end
end
