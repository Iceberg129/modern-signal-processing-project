function out=verify_short_window(file)
% MATLAB/Octave: independent frequency fitting for the two 64-sample test sets.
% Call verify_short_window from study/. No toolboxes or Python runtime needed.
% The receiver data are supplied as complex arrays in short_window.mat.
if nargin<1
    file=fullfile(fileparts(mfilename('fullpath')),'data','short_window.mat');
end
d=load(file); T=size(d.samples,2); n=size(d.samples,3); assert(n==64)
K=4; fs=1000; P=perms(1:K); truth=[40 180 191 -100]; out=zeros(2,4);
for s=1:2
    freq=zeros(T,K);
    for t=1:T
        z=reshape(d.samples(s,t,:),[],1);
        % Estimation uses neither the scoring template nor Python's answer.
        freq(t,:)=fit_lines(z,K,fs);
    end
    err=zeros(T,K); deviations=zeros(T,K);
    for t=1:T
        f=freq(t,:); delta=abs(mod(bsxfun(@minus,f(P),truth)+fs/2,fs)-fs/2);
        [~,j]=min(sum(delta.^2,2)); err(t,:)=delta(j,:);
        q=reshape(d.py_freq(s,t,1:K),1,[]);
        deviations(t,:)=abs(mod(sort(q)-sort(f)+fs/2,fs)-fs/2);
    end
    ok=all(err(:,2:3)<5.5,2); tight=all(err(:,2:3)<2,2);
    assert(max(deviations(:))<1e-5);
    out(s,:)=[d.snr(s),sum(ok),sum(tight),max(deviations(:))];
    fprintf('SNR %2d dB, resolved %d/%d, within 2 Hz %d/%d, max disagreement %.4g Hz\n',...
        d.snr(s),sum(ok),T,sum(tight),T,out(s,4));
end
if T==500
    assert(isequal(out(:,2:3),[385,157;481,360]));
end
end

function f=fit_lines(z,K,fs)
n=length(z); m=4096; axisf=[0:m/2-1,-m/2:-1]'*(fs/m);
t=((0:n-1)'-(n-1)/2)/fs; f=zeros(1,0); r=z;
for k=1:K
    q=abs(fft(r,m));
    for j=1:k-1
        q(abs(mod(axisf-f(j)+fs/2,fs)-fs/2)<0.2*fs/n)=0;
    end
    [~,i]=max(q); f=[f,axisf(i)]; %#ok<AGROW>
    A=exp(2i*pi*t*f); r=z-A*(A\z);
end
for it=1:5
    A=exp(2i*pi*t*f); a=A\z; r=z-A*a;
    D=bsxfun(@times,A,(2i*pi*t)*a.');
    B=D-A*(A\D);
    step=[real(B);imag(B)]\[real(r);imag(r)];
    step=min(max(step,-fs/(2*n)),fs/(2*n));
    if max(abs(step))<1e-5,break;end
    accept=false;
    for alpha=2.^(0:-1:-4)
        v=mod(f+alpha*step.'+fs/2,fs)-fs/2;
        dist=abs(mod(bsxfun(@minus,v,v.')+fs/2,fs)-fs/2)+fs*eye(K);
        if min(dist(:))<0.2*fs/n,continue;end
        V=exp(2i*pi*t*v);
        if norm(z-V*(V\z))<norm(r)
            f=v; accept=true; break
        end
    end
    if ~accept,break;end
end
end
