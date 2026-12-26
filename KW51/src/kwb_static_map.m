function [J,audit]=kwb_static_map(K,T,H,dof,bearingX)
% Exact static influence of prescribed longitudinal bearing movements.
% K,T use the four-free model with a sum-zero translation gauge.
U=[1 -1 0 0;1 1 -2 0;1 1 1 -3]';U=U./sqrt(sum(U.^2,1));
Ebx=T(bearingX,:);X=K\(Ebx'*U);Cb=U'*Ebx*X;
assert(rcond(full(Cb))>1e-12,'KW51:BearingMap','Singular relative-bearing compliance.');
rigid=double(mod(round(dof(:)*100),100)==1);
J=full(H*T*(X/Cb)*U'/1000+(H*rigid)*ones(1,4)/4000);
audit=struct('common_translation_strain_error',norm(J(1:5,:)*ones(4,1)), ...
 'imposed_movement_error',norm(Ebx*(X/Cb)-U,'fro'), ...
 'leuven_identity_error',norm(J(6:7,:)-[0 0 1 0;0 0 0 1],'fro'), ...
 'relative_compliance_condition',cond(full(Cb)), ...
 'units','microstrain per mm for strain; mm per mm for displacement');
assert(audit.common_translation_strain_error<1e-7,'KW51:BearingMap','Rigid translation creates strain.');
assert(audit.imposed_movement_error<1e-7,'KW51:BearingMap','Imposed movements not reproduced.');
assert(audit.leuven_identity_error<1e-7,'KW51:BearingMap','Leuven displacement mapping is inconsistent.');
end
