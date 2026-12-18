clear; 
clc; 
close all;

cams = webcamlist;
if isempty(cams)
    error('No USB webcam or digital microscope detected.');
end
cam = webcam(numel(cams));
try
    rawFrame = snapshot(cam);
    grayFrame = im2gray(rawFrame);
    filteredFrame = adapthisteq(medfilt2(grayFrame, [3 3]), 'ClipLimit', 0.02);
    segmentedFrame = imbinarize(filteredFrame, 'adaptive', 'ForegroundPolarity', 'dark', 'Sensitivity', 0.5);
    edgeFrame = edge(filteredFrame, 'Canny');

    hFig = figure('Name', 'Digital Microscope - Leaf Specimen Analysis', 'NumberTitle', 'off');
    tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    nexttile;
    h1 = imshow(rawFrame);
    title('1. Raw Specimen Feed');

    nexttile;
    h2 = imshow(filteredFrame);
    title('2. Grayscale & Spatially Filtered');

    nexttile;
    h3 = imshow(segmentedFrame);
    title('3. Adaptive Thresholding');

    nexttile;
    h4 = imshow(edgeFrame);
    title('4. Canny Edge Detection');

    while isvalid(hFig)
        rawFrame = snapshot(cam);
        grayFrame = im2gray(rawFrame);
        filteredFrame = adapthisteq(medfilt2(grayFrame, [3 3]), 'ClipLimit', 0.02);
        segmentedFrame = imbinarize(filteredFrame, 'adaptive', 'ForegroundPolarity', 'dark', 'Sensitivity', 0.5);
        edgeFrame = edge(filteredFrame, 'Canny');

        if ~isvalid(hFig)
            break;
        end
        h1.CData = rawFrame;
        h2.CData = filteredFrame;
        h3.CData = segmentedFrame;
        h4.CData = edgeFrame;
        drawnow limitrate;
    end

    imwrite(rawFrame, 'leaf_raw.png');
    imwrite(filteredFrame, 'leaf_filtered.png');
    imwrite(segmentedFrame, 'leaf_thresholded.png');
    imwrite(edgeFrame, 'leaf_edges.png');
    clear cam;
catch ME
    clear cam;
    rethrow(ME);
end
