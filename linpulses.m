function y = linpulses(a,Nxs,pls)

T=1;
dt=T/Nxs;
Na=length(a);
df=1/(T*Na);
N=Na*Nxs;
N1=floor(N/2);
N2=ceil(N/2)-1;
f=df*[0:N2,-N1:-1];

H=trans_func(pls,f);

norm=sqrt(N/dt/sum(abs(H).^2));
H=H*norm;

y=zeros(1,N);
y(1:Nxs:N)=a;

Y=fft(y);
Y=Y.*H;
y=ifft(Y);

end