clear; 
clc; 
close all;

micronsPerPixel = 2.5;
minVeinPixels = 30;
minCellPixels = 50;
maxCellPixels = 50000;

cams = webcamlist;
if isempty(cams)
    error('No USB webcam or digital microscope detected.');
end

cam = webcam(numel(cams));
se = strel('disk', 1);

try
    rawFrame = snapshot(cam);
    grayFrame = im2gray(rawFrame);
    filteredFrame = adapthisteq(medfilt2(grayFrame, [3 3]), 'ClipLimit', 0.02);
    bwFrame = imbinarize(filteredFrame, 'adaptive', 'ForegroundPolarity', 'dark', 'Sensitivity', 0.5);

    veinMask = bwareaopen(imclose(~bwFrame, se), minVeinPixels);
    veinSkel = bwskel(veinMask, 'MinBranchLength', 10);
    cellMask = bwareafilt(imclearborder(~veinMask), [minCellPixels maxCellPixels]);
    edgeFrame = edge(filteredFrame, 'Canny');

    L = bwlabel(cellMask);
    if max(L(:)) > 0
        cellVis = label2rgb(L, 'turbo', 'k', 'shuffle');
    else
        cellVis = zeros([size(cellMask), 3], 'uint8');
    end

    hFig = figure('Name', 'Digital Microscope - Quantitative Leaf Analysis', 'NumberTitle', 'off');
    t = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    hTitle = title(t, 'Initializing metrics...');

    nexttile;
    h1 = imshow(rawFrame);
    title('1. Raw Specimen Feed');

    nexttile;
    h2 = imshow(imoverlay(filteredFrame, veinSkel, [0 1 0]));
    title('2. Filtered + Vein Skeleton');

    nexttile;
    h3 = imshow(cellVis);
    title('3. Segmented Cells / Areoles');

    nexttile;
    h4 = imshow(edgeFrame);
    title('4. Canny Edge Map');

    totalPixels = numel(grayFrame);
    totalAreaMm2 = (totalPixels * micronsPerPixel^2) / 1e6;

    while isvalid(hFig)
        rawFrame = snapshot(cam);
        grayFrame = im2gray(rawFrame);
        filteredFrame = adapthisteq(medfilt2(grayFrame, [3 3]), 'ClipLimit', 0.02);
        bwFrame = imbinarize(filteredFrame, 'adaptive', 'ForegroundPolarity', 'dark', 'Sensitivity', 0.5);

        veinMask = bwareaopen(imclose(~bwFrame, se), minVeinPixels);
        veinSkel = bwskel(veinMask, 'MinBranchLength', 10);
        cellMask = bwareafilt(imclearborder(~veinMask), [minCellPixels maxCellPixels]);
        edgeFrame = edge(filteredFrame, 'Canny');

        stats = regionprops(cellMask, 'Area', 'Perimeter', 'EquivDiameter', 'Circularity');
        veinAreaPct = (nnz(veinMask) / totalPixels) * 100;
        veinLengthMm = (nnz(veinSkel) * micronsPerPixel) / 1000;
        veinDensity = veinLengthMm / totalAreaMm2;
        cellCount = numel(stats);

        if cellCount > 0
            meanCellAreaUm2 = mean([stats.Area]) * (micronsPerPixel^2);
        else
            meanCellAreaUm2 = 0;
        end

        L = bwlabel(cellMask);
        if max(L(:)) > 0
            cellVis = label2rgb(L, 'turbo', 'k', 'shuffle');
        else
            cellVis = zeros([size(cellMask), 3], 'uint8');
        end

        if ~isvalid(hFig)
            break;
        end

        h1.CData = rawFrame;
        h2.CData = imoverlay(filteredFrame, veinSkel, [0 1 0]);
        h3.CData = cellVis;
        h4.CData = edgeFrame;
        hTitle.String = sprintf('Vein Area: %.1f%% | Vein Density: %.2f mm/mm^2 | Cells: %d | Mean Area: %.1f um^2', ...
            veinAreaPct, veinDensity, cellCount, meanCellAreaUm2);
        drawnow limitrate;
    end

    edgeDensityPct = (nnz(edgeFrame) / totalPixels) * 100;

    if cellCount > 0
        cellAreasUm2 = [stats.Area]' * (micronsPerPixel^2);
        cellDiamUm = [stats.EquivDiameter]' * micronsPerPixel;
        cellCirc = [stats.Circularity]';
        medianCellAreaUm2 = median(cellAreasUm2);
        meanDiamUm = mean(cellDiamUm);
        meanCirc = mean(cellCirc);
    else
        cellAreasUm2 = [];
        medianCellAreaUm2 = 0;
        meanDiamUm = 0;
        meanCirc = 0;
    end

    summaryTable = table( ...
        veinAreaPct, veinLengthMm, veinDensity, edgeDensityPct, ...
        cellCount, meanCellAreaUm2, medianCellAreaUm2, meanDiamUm, meanCirc, ...
        'VariableNames', { ...
            'VeinArea_Pct', 'TotalVeinLength_mm', 'VeinDensity_mm_per_mm2', ...
            'EdgeDensity_Pct', 'CellCount', 'MeanCellArea_um2', ...
            'MedianCellArea_um2', 'MeanEquivDiam_um', 'MeanCircularity'});

    disp(summaryTable);

    imwrite(rawFrame, 'leaf_raw.png');
    imwrite(imoverlay(filteredFrame, veinSkel, [0 1 0]), 'leaf_vein_skeleton.png');
    imwrite(cellVis, 'leaf_cells_labeled.png');
    imwrite(edgeFrame, 'leaf_edges.png');

    if ~isempty(cellAreasUm2)
        figure('Name', 'Cell Area Distribution', 'NumberTitle', 'off');
        histogram(cellAreasUm2, 20);
        xlabel('Cell / Areole Area (\mum^2)');
        ylabel('Count');
        title('Distribution of Detected Leaf Cell / Areole Areas');
        grid on;
    end

    clear cam;
catch ME
    clear cam;
    rethrow(ME);
end
