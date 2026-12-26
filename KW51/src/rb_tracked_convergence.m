function T=rb_tracked_convergence(ref,targ,noise,orders,sizes,names)
% Relative Frobenius error of each covariance or gain over active target rows
% and all reference likelihood rows. The complete empirical row is the denominator.
[base,G0]=blocks(1:916);
rows=cell(8*7*4,5);r=0;
for rep=1:8
    for k=[sizes,916]
        if k==916,C=base;G=G0;else,[C,G]=blocks(orders(1:k,rep));end
        for j=1:4
            r=r+1;rows(r,:)={rep-1,k,names{j},norm(C{j}-base{j},'fro')/norm(base{j},'fro'), ...
                norm(G{j}-G0{j},'fro')/norm(G0{j},'fro')};
        end
    end
end
T=cell2table(rows,'VariableNames',{'ordering','pairs','target','covariance_fraction','gain_fraction'});
    function [C,G]=blocks(idx)
        x=ref(idx,:);a=(x-mean(x,1))'/sqrt(numel(idx));L=chol(a*a'+diag(noise),'lower');
        C=cell(1,4);G=C;
        for jj=1:4
            v=targ(idx,:,jj);b=(v-mean(v,1))'/sqrt(numel(idx));C{jj}=b*a';
            G{jj}=(L'\(L\C{jj}'))';
        end
    end
end
