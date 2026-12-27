function pairedFrontier(db)
% Evaluate the shipped kernels without changing their decisions or scores.
seeds = [70521,42,137,2024,7919,31415];
v = 10^(-db/10);
a = [1+1i;-1+1i;1-1i;-1-1i]/sqrt(2);
names = [compose('U%d',1:6),compose('Block%d',1:6),compose('CMF%d',1:6)];
N = numel(names);
cal = zeros(3200*50,N);
scales = zeros(1,N);
fid = fopen(sprintf('paired%d.csv',db),'wt');
finish = onCleanup(@()fclose(fid));
fprintf(fid,'seed,frame,EsN0,receiver,BER,GMI_Nc,scale,SymbolS1,mf1r,mf1i\n');
for seed=seeds
    p=load(sprintf('packets%d.mat',seed));
    for f=1:size(p.x,3)
        g=p.g(:,:,f); h=p.h(:,:,:,f); x=p.x(:,:,f);
        rx=sqrt(v)*p.w(:,:,f);
        for u=1:16
            rx=rx+conv2(reshape(g(:,u)*x(u,:),[],1),h(:,:,u));
        end
        [mf,G,H,y]=musaObservation(g,h,100,rx);
        initial={zeros(4,16,100),MMSE_SIC(H,y,a,v),cmfSic(g,h,100,rx,a,v)};
        truth=1+double(real(x)<0)+2*double(imag(x)<0);
        for family=1:3
            args={mf,G,a,v,6,initial{family},family>1};
            [dec,s]=umpaCore_mex(args{:});
            if seed==42 && f==1
                [d0,s0]=ReceiverIterations(args{:});
                assert(isequal(dec,d0) && max(abs(s(:)-s0(:)))<1e-8);
            end
            [ber,sym]=receiverMetrics(dec,s,truth);
            z=reshape(s,4,[]);
            r=max(z(1,:),z(3,:))-max(z(2,:),z(4,:));
            q=max(z(1,:),z(2,:))-max(z(3,:),z(4,:));
            margin=[reshape(r,1600,6).*sign(real(x(:)));reshape(q,1600,6).*sign(imag(x(:)))];
            assert(max(abs(mean(margin<0)-ber.'))<1e-10);
            idx=(family-1)*6+(1:6);
            if seed==70521
                cal((f-1)*3200+(1:3200),idx)=margin;
            else
                gmi=(1-mean(softplus(-margin.*scales(idx)),1)/log(2))/4;
                for it=1:6
                    j=idx(it);
                    fprintf(fid,'%d,%d,%d,%s,%.14g,%.15g,%.12g,%.15g,%.15g,%.15g\n',...
                        seed,f,db,names{j},ber(it),gmi(it),scales(j),sym(it)/8,real(mf(1)),imag(mf(1)));
                end
            end
        end
        if mod(f,50)==0, fprintf('SNR %d seed %d completed %d packets\n',db,seed,f); end
    end
    if seed==70521
        for j=1:N
            scales(j)=fminbnd(@(b) mean(softplus(-cal(:,j)*b)),0,150,optimset('TolX',1e-6));
        end
    end
end
end
function y=softplus(z)
y=max(z,0)+log1p(exp(-abs(z)));
end
