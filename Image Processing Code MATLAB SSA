clc
% Load the high-speed video recorded at 240 fps
% videoPath = 'water_jet2.mp4'; 
% v = VideoReader(videoPath);

% Read a representative frame where the instability waves are clearly defined
% (You can loop through frames or select a specific stable frame)
% frameNumber = 1000; 
% rawFrame = read(v, frameNumber); 

clc
% Load the representative frame where the instability waves are clearly defined.
% The image must be located in the same folder as this script.
imagePath = 'frame_instability.png';
rawFrame = imread(imagePath);

figure; imshow(rawFrame); title('Phase 1: Raw Image Frame');

%% Manually select two points on your physical calibration scale to find pixels per mm
% (e.g., select a 10 mm tick interval on your background grid)
fprintf('Click two points on the calibration scale separated by 10 mm...\n');
figure; imshow(rawFrame);
[calibX, calibY] = ginput(2);
close;

pixelDistance = abs(calibY(2) - calibY(1)); % Vertical pixel distance
physicalDistanceMM = 10; % Known distance in mm

% Pixel-to-millimeter transformation coefficient (mm/pixel)
C_px = physicalDistanceMM / pixelDistance; 
fprintf('Calibration Coefficient (C_px): %.4f mm/pixel\n', C_px);

%% --- UPGRADE 1: REGION OF INTEREST (ROI) CROPPING ---
% Open an interactive window to crop a tight box around ONLY the water jet
fprintf('Select a rectangular crop box around the water jet (exclude the ruler!)...\n');
[croppedFrame, roiRect] = imcrop(rawFrame); 
% Alternatively, hardcode the pixel coordinates once you know them:
% croppedFrame = rawFrame(:, 1:350, :); % Example: keep only the first 350 column pixels

% Proceed with the grayscale conversion on the cropped area
grayFrame = rgb2gray(croppedFrame);



% 1. Find the horizontal midpoint of your cropped grayscale jet image
[rows, cols] = size(grayFrame);
midPoint = round(cols / 2);

% 2. Slice the image into left and right halves
leftHalf  = grayFrame(:, 1:midPoint);
rightHalf = grayFrame(:, midPoint+1:end);

% 3. Apply custom threshold values to each side
% (Lower the left threshold so it picks up the fainter/darker left boundary)
threshLeft  = 0.82; 
threshRight = 0.65; 

bwLeft  = imbinarize(leftHalf, threshLeft);
bwRight = imbinarize(rightHalf, threshRight);



% 4. Stitch the binary pieces back together into a single mask
bwFrame = [bwLeft, bwRight];



%% --- UPGRADE 2: VERTICAL MORPHOLOGICAL OPENING ---
% Create a vertical line structuring element (e.g., 25 pixels tall, 90 degrees)
se_vertical = strel('line', 25, 90);

% Clean up the mask: 'imopen' removes thin structures that don't match the vertical line
bwClean = imopen(bwFrame, se_vertical);

% Fill any internal hollow holes inside the water core caused by lighting reflections
bwClean = imfill(bwClean, 'holes');

% Erase any remaining floating noise blobs smaller than 1000 pixels
bwClean = bwareaopen(bwClean, 1000);

% 3. Apply Canny edge-detection to isolate jet boundaries
jetEdges = edge(bwClean, 'Canny');

figure;
subplot(1,2,1); imshow(bwClean); title('Binarized & Cleaned Core');
subplot(1,2,2); imshow(jetEdges); title('Phase 3: Isolated Canny Edges');
%%

% %%
[numRows, numCols] = size(jetEdges);

% Pre-allocate vectors
leftBoundary = zeros(numRows, 1);
rightBoundary = zeros(numRows, 1);
radiusPixels = zeros(numRows, 1);

% Identify the nozzle exit row index in your cropped/framed window
nozzleRow = 1; % Adjust if the nozzle lip starts lower in the frame

% Loop through each row to track boundaries
for x_idx = nozzleRow:numRows
    rowPixels = find(jetEdges(x_idx, :));

    if length(rowPixels) >= 2
        leftBoundary(x_idx) = rowPixels(1);      % First active edge pixel
        rightBoundary(x_idx) = rowPixels(end);   % Last active edge pixel

        % Local radius in pixels
        radiusPixels(x_idx) = (rightBoundary(x_idx) - leftBoundary(x_idx)) / 2;
    else
        radiusPixels(x_idx) = NaN; % Handle rows with broken edges
    end
end


% Remove unassigned rows before the nozzle exit
validIndices = nozzleRow:numRows;
radiusPixels = radiusPixels(validIndices);

% Convert pixel coordinates to physical metric dimensions (meters)
x_physical = (validIndices - nozzleRow)' * C_px * 1e-3; % Downstream distance in meters
radius_physical = radiusPixels * C_px * 1e-3;           % Radius in meters

% --- NEW: FILTER OUT ANY ROWS CONTAINING NaN VALUES ---
% This creates a logical vector that is true ONLY where data is clean
cleanDataMask = ~isnan(radius_physical); 

% Keep only the clean, non-NaN entries in both vectors
x_clean = x_physical(cleanDataMask);
radius_clean = radius_physical(cleanDataMask);

% --- COMPUTE THE DYNAMIC BASELINE USING CLEAN DATA ---
% Run polyfit on the clean variables so it doesn't break
p_gravity = polyfit(x_clean, radius_clean, 2);

% Evaluate the baseline trend across your original physical x array 
% so you can subtract it row-by-row
R0_dynamic = polyval(p_gravity, x_physical); 

% Phase 4: Compute wave envelope amplitude using the dynamic baseline
A_x = abs(radius_physical - R0_dynamic);

% Filter out zeroes or negative values (and remaining NaNs) before taking log
validAmplitudes = (A_x > 0) & (~isnan(A_x));
x_regression = x_physical(validAmplitudes);
A_regression = A_x(validAmplitudes);

% Take the natural logarithm of the wave amplitudes
ln_A = log(A_regression);

%% Phase 5: Advanced Optimization and Clean Plotting

% 1. Recalculate peaks with a safety distance filter to ignore camera noise
[peakAmplitudes, peakIndices] = findpeaks(A_regression, 'MinPeakDistance', 10);
x_peaks = x_regression(peakIndices);
ln_A_peaks = log(peakAmplitudes);

% 2. Define and isolate your true linear instability growth zone window
x_start = 0.00; % meters
x_end   = 0.1; % meters
linearZone = (x_peaks >= x_start) & (x_peaks <= x_end);
x_linear_fit = x_peaks(linearZone);
ln_A_linear_fit = ln_A_peaks(linearZone);

% 3. Calculate your highly accurate final spatial growth rate slope
p_final = polyfit(x_linear_fit, ln_A_linear_fit, 1);
experimental_alpha_i = -p_final(1);
fprintf('Experimental Spatial Growth Rate (alpha_i): %.4f m^-1\n', experimental_alpha_i);

% 4. Generate fit lines strictly inside your linear regime window for display
fitted_x_range = linspace(x_start, x_end, 100);
fitted_ln_A = polyval(p_final, fitted_x_range);

%% Generate the Professional Report Figure
figure('Color', 'w');

% Plot ALL raw data points (the grey background oscillations)
plot(x_regression, ln_A, 'o', 'Color', [0.7 0.7 0.7], 'MarkerSize', 4); hold on;

% Plot the filtered physical wave crests (the envelope peaks)
plot(x_peaks, ln_A_peaks, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6);

% Plot the final theoretical/experimental linear regression line inside the window
plot(fitted_x_range, fitted_ln_A, 'b-', 'LineWidth', 2.5);

% Draw visual vertical boundary lines showcasing your selected Linear Regime [x_start, x_end]
xline(x_start, 'k--', 'LineWidth', 1.2);
xline(x_end, 'k--', 'LineWidth', 1.2);

% Labeling and formatting updates
xlabel('Downstream Distance x (m)', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Log-Amplitude ln(A(x))', 'FontSize', 11, 'FontWeight', 'bold');
title('Phase 5: Linear Growth Rate Wave Envelope Fit', 'FontSize', 12, 'FontWeight', 'bold');

legend('Raw Wave Oscillations', ...
    'Extracted Wave Crests (Peaks)', ...
    sprintf('Linear Fit (\\alpha_i = %.2f m^{-1})', experimental_alpha_i), ...
    'Linear Regime Bounds', ...
    'Location', 'best');

grid on;
set(gca, 'FontSize', 10, 'LineWidth', 1.1);

% --- CONVERT TO NON-DIMENSIONAL SPATIAL GROWTH RATE ---
% Define the physical radius of the nozzle/jet entrance in meters
R_characteristic = 0.005; % 5 mm

% Multiply the dimensional alpha by the characteristic length
nondimensional_alpha_i = experimental_alpha_i * R_characteristic;

fprintf('Dimensional Growth Rate (alpha_i): %.4f m^-1\n', experimental_alpha_i);
fprintf('Non-Dimensional Growth Rate (alpha_i^*): %.4f\n', nondimensional_alpha_i);

