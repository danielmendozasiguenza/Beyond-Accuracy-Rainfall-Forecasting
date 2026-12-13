%% DHR-SDP: single-origin monthly rainfall forecasting at LABRADO
clearvars; clc;

%% User settings (monthly indices)
forecast_origin = 276;       % Last available observation
forecast_horizon = 24;       % Number of future months
calibration_window = 276;    % Number of historical months, including origin
save_results = true;

%% Load the demonstration dataset
base_dir = fileparts(mfilename('fullpath'));
data_dir = fullfile(base_dir,'data');
y = load(fullfile(data_dir,'rainfall_observations.dat'));
tr = load(fullfile(data_dir,'dhr_trend.dat'));
b12 = load(fullfile(data_dir,'dhr_harmonic_12_month.dat'));
b6 = load(fullfile(data_dir,'dhr_harmonic_6_month.dat'));
b4 = load(fullfile(data_dir,'dhr_harmonic_4_month.dat'));
c_tr = load(fullfile(data_dir,'climate_predictors_trend.dat'));
c12 = load(fullfile(data_dir,'climate_predictors_12_month.dat'));
c6 = load(fullfile(data_dir,'climate_predictors_6_month.dat'));
c4 = load(fullfile(data_dir,'climate_predictors_4_month.dat'));

%% Fixed model configuration and SDP estimation settings
nvr = -30; TVP = 1; opts = [500 0.0001 0 1 1 0];
c_tr = c_tr(:,[1 2 4 5 7 9 10]);
c12 = c12(:,[1 2 4 6 8 9]);
c6 = c6(:,[1 5]);
c4 = c4(:,[1 2 3 4 6 8]);

%% Construct the DHR basis and climate predictor matrices
nt = size(c_tr,2); n12 = size(c12,2);
n6 = size(c6,2); n4 = size(c4,2);
Z = [repmat(tr,1,nt), repmat(b12(:,1),1,n12), ...
    repmat(b12(:,2),1,n12), repmat(b6(:,1),1,n6), ...
    repmat(b6(:,2),1,n6), repmat(b4(:,1),1,n4), repmat(b4(:,2),1,n4)];
X = [c_tr c12 c12 c6 c6 c4 c4];
widths = [nt 2*n12 2*n6 2*n4];
edges = [0 cumsum(widths)];
ncoef = size(Z,2);

%% Validate the forecast configuration
settings = [forecast_origin forecast_horizon calibration_window];
assert(all(isfinite(settings) & settings>=1 & mod(settings,1)==0), ...
    'Forecast settings must be positive integers.');
assert(calibration_window<=forecast_origin, 'Calibration window exceeds available history.');
assert(calibration_window-forecast_horizon>ncoef, ...
    'Calibration window must provide more aligned samples than coefficients at every lead.');
assert(forecast_origin+forecast_horizon<=numel(y), ...
    'Forecast evaluation extends beyond the released dataset.');
assert(size(X,1)==numel(y) && size(Z,1)==numel(y) && size(X,2)==ncoef, ...
    'Input dimensions are inconsistent.');
assert(exist('sdp','file')~=0, 'The SDP estimation routine (sdp) must be on the MATLAB path.');

%% Fit a separate direct model for each lead time
first_month = forecast_origin-calibration_window+1;
lead = (1:forecast_horizon)';
target = forecast_origin+lead;
prediction = nan(forecast_horizon,1);
components = nan(forecast_horizon,4);
ncal = nan(forecast_horizon,1);
models = cell(forecast_horizon,1);
xpred = X(forecast_origin,:);
for h = 1:forecast_horizon
    % Align historical rainfall with climate predictors lagged by h months.
    tcal = (first_month+h:forecast_origin)';
    ycal = y(tcal); zcal = Z(tcal,:); xcal = X(tcal-h,:);
    assert(all(isfinite(ycal)) && all(isfinite(zcal(:))) && all(isfinite(xcal(:))), ...
        'Non-finite calibration data.');
    [fit,fitse,par,parse,zs,pars,parses,rsq,nvrid,y0] = ...
        sdp(ycal,zcal,xcal,TVP,nvr,opts);
    assert(size(zs,2)==ncoef && size(pars,2)==ncoef && size(zs,1)==size(pars,1), ...
        'Incompatible SDP output dimensions.');
    % Evaluate SDP functions at the fixed forecast origin; clamp to fitted ranges.
    vq = nan(1,ncoef);
    for w = 1:ncoef
        xw = zs(:,w); yw = pars(:,w);
        valid = isfinite(xw) & isfinite(yw);
        assert(any(valid),'Empty SDP function in column %d.',w);
        [xu,~,group] = unique(xw(valid));
        yu = accumarray(group,yw(valid),[],@mean);
        xx = min(max(xpred(w),xu(1)),xu(end));
        if numel(xu)==1
            vq(w) = yu(1);
        else
            vq(w) = interp1(xu,yu,xx,'linear');
        end
    end
    % Reconstruct the forecast from the trend and harmonic contributions.
    terms = Z(target(h),:).*vq;
    for k = 1:4
        components(h,k) = sum(terms(edges(k)+1:edges(k+1)));
    end
    prediction(h) = sum(terms);
    ncal(h) = numel(ycal);
    models{h} = struct('origin',forecast_origin,'lead',h,'target',target(h), ...
        'fit',fit,'fitse',fitse,'par',par,'parse',parse,'zs',zs,'pars',pars, ...
        'parses',parses,'rsq',rsq,'nvrid',nvrid,'y0',y0,'vq',vq);
end

%% Evaluate against held-out rainfall observations
observed = y(target);
results = table(target,repmat(forecast_origin,forecast_horizon,1),lead,ncal, ...
    observed,prediction,components(:,1),components(:,2),components(:,3),components(:,4), ...
    'VariableNames',{'Month','Origin','LeadMonths','CalibrationSamples','Observed', ...
    'Forecast','Trend','Harmonic12','Harmonic6','Harmonic4'});
disp(results);
valid = isfinite(observed) & isfinite(prediction);
o = observed(valid); p = prediction(valid);
RMSE = sqrt(mean((p-o).^2)); BIAS = mean(p-o);
R = NaN; KGE = NaN; beta = NaN; gamma = NaN;
% Modified Kling-Gupta efficiency (Kling et al., 2012).
if numel(o)>1 && std(o)>0 && std(p)>0 && mean(o)>0 && mean(p)>0
    R = corr(o,p); beta = mean(p)/mean(o);
    gamma = (std(p)/mean(p))/(std(o)/mean(o));
    KGE = 1-sqrt((R-1)^2+(beta-1)^2+(gamma-1)^2);
end
fprintf('RMSE=%.4f | BIAS=%.4f | R=%.4f | KGE2012=%.4f\n',RMSE,BIAS,R,KGE);
figure;
plot(target,observed,'k-o',target,prediction,'r-s','LineWidth',1.3);
grid on; xlabel('Monthly index'); ylabel('Rainfall');
legend('Observed','DHR-SDP','Location','best');
title('LABRADO: single-origin DHR-SDP forecast');

%% Export the forecast and fitted models
if save_results
    output_dir = fullfile(base_dir,'results');
    if ~exist(output_dir,'dir'), mkdir(output_dir); end
    writetable(results,fullfile(output_dir,'forecast_results.csv'));
    save(fullfile(output_dir,'forecast_models.mat'),'models','results', ...
        'forecast_origin','forecast_horizon','calibration_window','RMSE','BIAS','R','KGE','beta','gamma');
end
