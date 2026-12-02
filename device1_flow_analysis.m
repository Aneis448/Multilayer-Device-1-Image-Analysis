%% Device 1 image analysis: blue inlet OPEN vs. CLOSED (two screenshots)
% Compares two still images of the Y-channel:
%   open.png   -> both inlets flowing (laminar co-flow, clear divide)
%   closed.png -> blue inlet pressed shut with forceps
%
% In each image, many cross-sections are taken across the main channel,
% starting ~1 channel width past the Y-junction. Each cross-section gives:
%   1) Mean intensity   = how light the channel is overall
%                         (yellow = lighter, blue = darker on this camera)
%   2) Split index      = mean(top half) - mean(bottom half)
%                         (the "divide" between the two streams)
% Intensities are divided by plain-PDMS background in the same image, so
% differences in screen brightness / phone exposure between photos cancel.
%
% Statistics: Welch's two-sample t-test (open vs. closed cross-sections).
% Needs: Image Processing Toolbox + Statistics and Machine Learning Toolbox
clear; close all; clc;

%% ===================== USER SETTINGS =====================
files     = {'open.png', 'closed.png'};
labels    = {'Blue open', 'Blue closed'};
usePreset = true;   % true = use the regions measured on the original screenshots
                    % false = click the regions yourself (needed for any new image)
stepPx    = 10;     % [px] spacing between cross-sections (n per image)
widthFrac = 0.8;    % fraction of channel width used (skips bright wall edges)
nAcross   = 60;     % points sampled across each cross-section
alpha     = 0.05;
outPrefix = 'Device1';

% Preset regions (pixel coordinates in the original screenshots):
%   center = [x1 y1; x2 y2] along the channel centerline (start, end)
%   walls  = [x y_top; x y_bottom] at one position, to set channel width
%   bg     = [xmin ymin width height] box of plain PDMS background
preset(1).center = [1002 502; 1232 495];  preset(1).walls = [1002 457; 1002 548];
preset(1).bg     = [1100 700 400 200];
preset(2).center = [ 690 320;  905 313];  preset(2).walls = [ 905 275;  905 351];
preset(2).bg     = [1100 550 400 200];
%% ==========================================================

cOpen = [0.85 0.65 0.10];  cClosed = [0.15 0.35 0.75];  cols = {cOpen, cClosed};
R = struct();
figROI = figure('Color','w','Position',[50 50 1400 450]);

for i = 1:2
    img = imread(files{i});
    if size(img,3) == 4, img = img(:,:,1:3); end      % drop alpha channel
    if size(img,3) == 3, img = rgb2gray(img); end
    img = im2double(img);

    figure(figROI); subplot(1,2,i); imshow(img); hold on; title(labels{i});

    if usePreset
        xc = preset(i).center(:,1); yc = preset(i).center(:,2);
        xw = preset(i).walls(:,1);  yw = preset(i).walls(:,2);
        bgMask = false(size(img));
        b = preset(i).bg;
        bgMask(b(2):b(2)+b(4), b(1):b(1)+b(3)) = true;
    else
        title({labels{i}, 'Click 2 points along the channel CENTER:', ...
               'start ~1 width past the junction, end ~2.5 widths later'});
        [xc, yc] = ginput(2);
        title({labels{i}, 'Click the TOP wall, then the BOTTOM wall'});
        [xw, yw] = ginput(2);
        title({labels{i}, 'Drag a box on plain PDMS background, then double-click'});
        hb = drawrectangle('Color','y'); wait(hb); bgMask = createMask(hb);
        b = hb.Position;
    end
    rectangle('Position', b, 'EdgeColor', 'y', 'LineWidth', 1.5);

    % --- sampling grid (rows = cross-sections along the channel) ---
    L   = hypot(diff(xc), diff(yc));
    W   = hypot(diff(xw), diff(yw));
    u   = [diff(xc) diff(yc)] / L;          % along channel
    nrm = [-u(2) u(1)];                     % across channel
    if dot(nrm, [xw(2)-xw(1), yw(2)-yw(1)]) < 0, nrm = -nrm; end  % top -> bottom
    sVec = 0 : stepPx : L;
    tVec = linspace(-widthFrac*W/2, widthFrac*W/2, nAcross);
    [T, S] = meshgrid(tVec, sVec);
    Xq = xc(1) + S*u(1) + T*nrm(1);
    Yq = yc(1) + S*u(2) + T*nrm(2);
    plot(Xq', Yq', '-', 'Color', [cols{i} 0.6]);   % show each cross-section

    bg   = median(img(bgMask));
    vals = interp2(img, Xq, Yq, 'linear') / bg;    % rows = cross-sections
    half = floor(nAcross/2);

    R(i).profiles = vals;
    R(i).meanI    = mean(vals, 2);
    R(i).split    = mean(vals(:,1:half), 2) - mean(vals(:,half+1:end), 2);
    R(i).widthPx  = W;
    fprintf('%s: %d cross-sections, channel width %.0f px, background %.3f\n', ...
            labels{i}, numel(sVec), W, bg);
end
exportgraphics(figROI, [outPrefix '_ROIs.png'], 'Resolution', 300);

%% ---- Statistics: Welch's two-sample t-test ----
metricNames = {'meanI', 'split'};
prettyNames = {'Mean normalised intensity', 'Split index (top - bottom)'};
fprintf('\n=== Results (alpha = %.2f) ===\n', alpha);
fprintf('n = %d (open) and %d (closed) cross-sections, %d px apart\n', ...
        numel(R(1).meanI), numel(R(2).meanI), stepPx);
S = struct();
for m = 1:2
    a = R(1).(metricNames{m});  b = R(2).(metricNames{m});
    [~, p, ci, st] = ttest2(a, b, 'Vartype', 'unequal', 'Alpha', alpha);
    d  = (mean(b) - mean(a)) / sqrt((var(a) + var(b))/2);   % Cohen's d
    pW = ranksum(a, b);
    fprintf('\n%s\n  Open:   %.3f +/- %.3f (mean +/- SD)\n  Closed: %.3f +/- %.3f\n', ...
            prettyNames{m}, mean(a), std(a), mean(b), std(b));
    fprintf('  Welch t(%.1f) = %.2f, p = %.3g, 95%% CI of (open - closed) [%.3f, %.3f]\n', ...
            st.df, st.tstat, p, ci(1), ci(2));
    fprintf('  Cohen''s d = %.2f; Wilcoxon rank-sum p = %.3g\n', d, pW);
    S(m).p = p;
end

%% ---- Results figure (for Fig. 3) ----
fig = figure('Color','w','Position',[100 100 1250 380]);

subplot(1,3,1); hold on
x = linspace(0, 1, nAcross);
for i = 1:2
    P = R(i).profiles; mu = mean(P,1); sd = std(P,0,1);
    fill([x fliplr(x)], [mu+sd fliplr(mu-sd)], cols{i}, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    h(i) = plot(x, mu, 'Color', cols{i}, 'LineWidth', 2); %#ok<SAGROW>
end
xlabel('Position across channel (0 = top, 1 = bottom)');
ylabel('Normalised intensity');
legend(h, labels, 'Location', 'best'); box on
title('(a) Intensity across the main channel');

for m = 1:2
    subplot(1,3,m+1); hold on
    a = R(1).(metricNames{m}); b = R(2).(metricNames{m});
    scatter(1 + 0.1*randn(size(a)), a, 22, cOpen,   'filled', 'MarkerFaceAlpha', 0.6);
    scatter(2 + 0.1*randn(size(b)), b, 22, cClosed, 'filled', 'MarkerFaceAlpha', 0.6);
    errorbar([1 2], [mean(a) mean(b)], [std(a) std(b)], 'ko', ...
             'MarkerFaceColor', 'k', 'LineWidth', 2, 'CapSize', 15);
    xlim([0.5 2.5]); xticks([1 2]); xticklabels(labels); box on
    ylabel(prettyNames{m});
    title(sprintf('(%s) Welch t-test: p = %.2g', char('a'+m), S(m).p));
end
exportgraphics(fig, [outPrefix '_results.png'], 'Resolution', 300);

%% ---- Save numbers ----
cond = [repmat("open", numel(R(1).meanI), 1); repmat("closed", numel(R(2).meanI), 1)];
writetable(table(cond, [R(1).meanI; R(2).meanI], [R(1).split; R(2).split], ...
    'VariableNames', {'condition','mean_intensity','split_index'}), [outPrefix '_crosssections.csv']);
fprintf('\nSaved %s_ROIs.png, %s_results.png, %s_crosssections.csv\n', outPrefix, outPrefix, outPrefix);