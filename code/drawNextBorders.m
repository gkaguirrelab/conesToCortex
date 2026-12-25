function fig = drawNextBorders(set, options)
% Open drawBorders on the next hemisphere the rater has not finished
%
% Syntax:
%   drawNextBorders()
%   drawNextBorders("test")
%   drawNextBorders("tome", rater="GKA")
%
% Description:
%   Goes through the subjects of the set (borderTrainingSets) in order,
%   lh then rh, and opens drawBorders on the first hemisphere without a
%   saved drawing that has all six lines. Prints progress.
%
% Inputs:
%   set                   - "practice" (default), "test" or "tome".
%
% Optional key/value pairs:
%   rater                 - String. Default the preference
%                           conesToCortex/rater.
%
% Outputs:
%   fig                   - Figure handle (empty when the set is done).
%
% Examples:
%{
    setpref('conesToCortex', 'rater', 'GKA');
    drawNextBorders("practice");
%}

arguments
    set (1,1) string {mustBeMember(set, ["practice", "test", "tome"])} = "practice"
    options.rater (1,1) string = ""
end

rater = options.rater;
if strlength(rater) == 0
    if ispref('conesToCortex', 'rater')
        rater = string(getpref('conesToCortex', 'rater'));
    else
        error('drawNextBorders:rater', ['Give rater="<ID>" or set ' ...
            'setpref(''conesToCortex'', ''rater'', ''<ID>'').']);
    end
end
sets = borderTrainingSets();
subjects = sets.(set);
dataset = "nyu";
if set == "tome"
    dataset = "tome";
end
folder = drawnBordersDir(rater, dataset);
done = 0;
fig = [];
for s = subjects'
    for hemi = ["lh", "rh"]
        f = fullfile(folder, s + "_" + hemi + ".mat");
        if isfile(f)
            L = load(f, 'D');
            if L.D.complete
                done = done + 1;
                continue
            end
        end
        fprintf('%s set: %d of %d hemispheres done; opening %s %s\n', ...
            set, done, 2 * numel(subjects), s, hemi);
        fig = drawBorders(dataset, s, hemi, rater=rater);
        return
    end
end
fprintf('%s set: all %d hemispheres done.\n', set, 2 * numel(subjects));

end
