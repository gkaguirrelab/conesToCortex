function T = retinoMapFeatures(subj, options)
% Features of V1 pRF maps that bear on polar-angle asymmetry estimates
%
% Syntax:
%   T = retinoMapFeatures(subj)
%   T = retinoMapFeatures(subj, eccRange=[1 8], r2Min=0.1)
%
% Description:
%   For each hemisphere, summarises the empirical pRF map inside V1 (the
%   Bayesian-inferred V1 label), over vertices whose empirical
%   eccentricity is within eccRange and whose R² >= r2Min:
%
%     coverage   how much of the polar-angle range the map reaches:
%                fractions of vertices with folded angle within 15 deg
%                of the upper vertical meridian (UVM, 0), of the lower
%                vertical meridian (LVM, 180) and of the horizontal
%                (75-105); and the 2nd and 98th percentiles of the
%                folded angle. An unbiased map of V1 reaches 0 and 180.
%     smoothness the median change of the folded polar angle across a
%                mesh edge, per mm, for the empirical and the inferred
%                maps (both vertices of the edge selected).
%     agreement  median absolute difference between the empirical and
%                inferred polar angle (deg) and eccentricity (log10
%                ratio).
%     quality    median R²; median pRF size (sigma, deg) at 2-4 deg.
%     mesh       vertex count and mean midgray edge length in V1 (mm).
%
%   Polar angle: neuropythy's convention, folded over hemifields
%   (0 = UVM, 90 = HM, 180 = LVM).
%
% Inputs:
%   subj                  - Struct from loadRetinoSubject or
%                           loadNYUSubject.
%
% Optional key/value pairs:
%   eccRange              - [min max] deg. Default [1 8].
%   r2Min                 - Default 0.1.
%   label                 - "inferred" (default) or "drawn" (NYU): the V1
%                           label used.
%
% Outputs:
%   T                     - Table, one row per hemisphere.
%
% Examples:
%{
    T = retinoMapFeatures(loadRetinoSubject("TOME_3001"));
    disp(T(:, {'hemi', 'fracUVM', 'fracLVM', 'angleP02', 'angleP98'}))
%}

arguments
    subj (1,1) struct
    options.eccRange (1,2) double = [1 8]
    options.r2Min (1,1) double = 0.1
    options.label (1,1) string {mustBeMember(options.label, ["inferred", "drawn"])} = "inferred"
end

rows = cell(numel(subj.hemi), 1);
for k = 1:numel(subj.hemi)
    h = subj.hemi(k);
    emp = h.empirical;
    inf = h.inferred;
    if options.label == "drawn"
        v1 = h.drawn.varea == 1;
    else
        v1 = inf.varea == 1;
    end
    sel = v1 & emp.eccen >= options.eccRange(1) & ...
        emp.eccen < options.eccRange(2) & emp.r2 >= options.r2Min;
    fe = abs(emp.angle);
    fi = abs(inf.angle);

    r.subject = subj.subject;
    r.hemi = string(h.name);
    r.nVertices = nnz(sel);
    r.fracUVM = mean(fe(sel) < 15);
    r.fracLVM = mean(fe(sel) > 165);
    r.fracHM = mean(abs(fe(sel) - 90) < 15);
    r.angleP02 = prctile(fe(sel), 2);
    r.angleP98 = prctile(fe(sel), 98);

    E = [h.faces(:,[1 2]); h.faces(:,[2 3]); h.faces(:,[3 1])];
    E = unique(sort(E, 2), 'rows');
    E = E(sel(E(:,1)) & sel(E(:,2)), :);
    len = vecnorm(h.midgray(E(:,1),:) - h.midgray(E(:,2),:), 2, 2);
    r.edgeLength = mean(len);
    r.gradEmpirical = median(abs(fe(E(:,1)) - fe(E(:,2))) ./ len);
    r.gradInferred = median(abs(fi(E(:,1)) - fi(E(:,2))) ./ len);

    da = abs(mod(emp.angle(sel) - inf.angle(sel) + 180, 360) - 180);
    r.angleDiffEmpInf = median(da);
    r.eccLogDiffEmpInf = median(abs(log10(emp.eccen(sel) ./ inf.eccen(sel))));
    r.medianR2 = median(emp.r2(sel));
    s24 = sel & emp.eccen >= 2 & emp.eccen < 4;
    r.sigma2to4 = median(emp.sigma(s24));
    rows{k} = struct2table(r);
end
T = vertcat(rows{:});

end
