%% ARX-SDP: single-origin monthly rainfall forecasting at LABRADO
clearvars; clc;

%% User settings (monthly indices)
forecast_origin = 276;       % Last available observation
forecast_horizon = 24;       % Number of future months
calibration_window = 276;    % Historical months, including origin
save_results = true;

%% Load the demonstration dataset
base_dir = fileparts(mfilename('fullpath'));
data_dir = fullfile(base_dir,'data');
y = load(fullfile(data_dir,'rainfall_observations.dat'));
GCS = load(fullfile(data_dir,'climate_predictors_monthly.dat'));

%% Fixed model configuration and SDP settings
p = 11;                      % Autoregressive order
nvr = -30; TVP = 1; opts = [500 0.0001 0 1 1 0];
ncoef = p + size(GCS,2);

%% Validate the forecast configuration
settings = [forecast_origin forecast_horizon calibration_window];
assert(all(isfinite(settings) & settings>=1 & mod(settings,1)==0), ...
    'Forecast settings must be positive integers.');
assert(calibration_window<=forecast_origin,'Calibration window exceeds available history.');
assert(calibration_window-max(p,forecast_horizon)>ncoef, ...
    'Calibration window must provide more aligned samples than coefficients.');
assert(forecast_origin+forecast_horizon<=numel(y),'Forecast exceeds released dataset.');
assert(size(GCS,1)==numel(y) && iscolumn(y),'Input dimensions are inconsistent.');
assert(all(isfinite(y)) && all(isfinite(GCS(:))),'Inputs contain NaN or Inf.');
assert(exist('sdp','file')~=0,'The SDP estimation routine must be on the MATLAB path.');
assert(exist('lagmatrix','file')~=0,'The lagmatrix function must be available.');

%% Prepare the fixed calibration window
first_month = forecast_origin-calibration_window+1;
ycal = y(first_month:forecast_origin);
xcal = GCS(first_month:forecast_origin,:);
Gf = xcal(end,:);
yextended = ycal;
lead = (1:forecast_horizon)';
target = forecast_origin+lead;
prediction = nan(forecast_horizon,1);
ncal = nan(forecast_horizon,1);
models = cell(forecast_horizon,1);
AR = lagmatrix(ycal,1:p);

%% Fit lead-specific models and forecast recursively (DirRec)
for h = 1:forecast_horizon
    % Preserve the original lagged SDP design, including leading missing values.
    Z = [AR lagmatrix(xcal,h)];
    [fit,fitse,par,parse,zs,pars,parses,rsq,nvrid,y0] = ...
        sdp(ycal,Z,[],TVP,nvr,opts);
    assert(isequal(size(zs),size(pars)) && size(zs,2)==ncoef, ...
        'Unexpected SDP output dimensions.');

    % Recover state-dependent relationships and average duplicate states.
    XSDP = cell(1,ncoef); YSDP = cell(1,ncoef);
    for w = 1:ncoef
        if w<=p, k=w; else, k=h; end
        X = zs(1:size(zs,1)-k,w);
        Y = pars(1:size(pars,1)-k,w);
        valid = isfinite(X) & isfinite(Y);
        assert(any(valid),'Empty SDP relationship at lead %d, column %d.',h,w);
        [X2,~,jx] = unique(X(valid));
        XSDP{w} = X2;
        YSDP{w} = accumarray(jx,Y(valid),[],@mean);
    end

    % Reconstruct the calibration series using observed predictors.
    reconstruction = nan(calibration_window,1);
    for t = max(p,h)+1:calibration_window
        xx = [ycal(t-(1:p))' xcal(t-h,:)];
        vq = evaluate_sdp(xx,XSDP,YSDP);
        reconstruction(t) = sum(vq.*xx);
    end

    % Use origin-time climate predictors and previous rainfall forecasts.
    xx = [yextended(end:-1:end-p+1)' Gf];
    vq = evaluate_sdp(xx,XSDP,YSDP);
    prediction(h) = sum(vq.*xx);
    assert(isfinite(prediction(h)),'Non-finite forecast at lead %d.',h);
    yextended = [yextended; prediction(h)];
    ncal(h) = calibration_window-max(p,h);
    models{h} = struct('lead',h,'target',target(h),'fit',fit,'fitse',fitse, ...
        'par',par,'parse',parse,'zs',zs,'pars',pars,'parses',parses, ...
        'rsq',rsq,'nvrid',nvrid,'y0',y0,'XSDP',{XSDP},'YSDP',{YSDP}, ...
        'reconstruction',reconstruction,'forecast_coefficients',vq, ...
        'prediction',prediction(h));
    fprintf('Origin %d | Lead %d | Forecast %.6f\n',forecast_origin,h,prediction(h));
end

%% Evaluate held-out rainfall using modified KGE (2012)
observed = y(target);
results = table(target,repmat(forecast_origin,forecast_horizon,1),lead,ncal, ...
    observed,prediction,prediction-observed,'VariableNames', ...
    {'Month','Origin','LeadTime','AlignedSamples','Observed','Predicted','Error'});
disp(results);
RMSE = sqrt(mean((prediction-observed).^2));
BIAS = mean(prediction-observed);
R = NaN; KGE = NaN; beta = NaN; gamma = NaN;
if numel(observed)>1 && std(observed)>0 && std(prediction)>0
    C = corrcoef(observed,prediction); R = C(1,2);
    if mean(observed)>0 && mean(prediction)>0
        beta = mean(prediction)/mean(observed);
        gamma = (std(prediction)/mean(prediction))/(std(observed)/mean(observed));
        KGE = 1-sqrt((R-1)^2+(beta-1)^2+(gamma-1)^2);
    end
end
fprintf('RMSE=%.4f | BIAS=%.4f | R=%.4f | KGE=%.4f\n',RMSE,BIAS,R,KGE);
figure;
plot(target,observed,'k-o',target,prediction,'r-s','LineWidth',1.3);
grid on; xlabel('Monthly index'); ylabel('Rainfall');
legend('Observed','ARX-SDP','Location','best');
title('ARX-SDP single-origin forecasting');

%% Export results and calibrated models
if save_results
    output_dir = fullfile(base_dir,'results');
    if ~exist(output_dir,'dir'), mkdir(output_dir); end
    writetable(results,fullfile(output_dir,'forecast_results.csv'));
    save(fullfile(output_dir,'forecast_models.mat'),'models','results', ...
        'forecast_origin','forecast_horizon','calibration_window','p', ...
        'RMSE','BIAS','R','KGE','beta','gamma');
end

%% Evaluate SDP coefficients within their calibrated state ranges
function vq = evaluate_sdp(xx,XSDP,YSDP)
vq = nan(size(xx));
for w = 1:numel(xx)
    X = XSDP{w}; Y = YSDP{w};
    x = min(max(xx(w),X(1)),X(end));
    if numel(X)==1
        vq(w) = Y(1);
    else
        vq(w) = interp1(X,Y,x,'linear');
    end
end
end
