function check_tail(out)
% Additional 16 dB Monte Carlo check for the white-noise Root-MUSIC benchmark.
% The 256-bin display grid does not enter the polynomial root calculation.
here=fileparts(mfilename('fullpath')); base=fullfile(here,'..','matlab_sim');
addpath(base,fullfile(base,'src'));
if nargin<1, out=fullfile(here,'rerun'); end
if ~exist(out,'dir'), mkdir(out); end
cfg=config_params(); seed=cfg.seed+150; rng(seed,'twister');
ft=cfg.uav.freqs_hz; amps=cfg.uav.amps; fs=cfg.fs; K=4; m=16; n=64;
T=6000; snr=16; pm=perms(1:K); sigma=sqrt(sum(amps.^2)/(2*10^(snr/10)));
omega=2*pi*(ft(:)/fs)*(0:n-1); err=zeros(T,K); freqs=zeros(T,K);
for i=1:T
    phase=2*pi*rand(1,K);
    y=amps*exp(1i*(omega+phase(:)))+sigma*(randn(1,n)+1i*randn(1,n));
    f=freq_subspace(y,m,K,fs,256,true);
    freq=f.f_rootmusic_hz;
    if i<=10
       ref=freq_subspace(y,m,K,fs,cfg.spec.nfft,true);
       assert(max(abs(ref.f_rootmusic_hz-freq))<1e-7);
    end
    D=abs(mod(freq(pm)-ft+fs/2,fs)-fs/2);
    [~,ix]=min(sum(D.^2,2)); err(i,:)=D(ix,:); freqs(i,:)=freq;
end
assert(all(isfinite(err(:))));
pair=err(:,2:3); ok=all(pair<5.5,2);
fprintf('Root-MUSIC @16 dB: %d/%d resolved; RMSE %.4f Hz\n',sum(ok),T,sqrt(mean(pair(:).^2)));
save(fullfile(out,'tail.mat'),'T','seed','ft','snr','n','m','err','freqs','-v7');
end
