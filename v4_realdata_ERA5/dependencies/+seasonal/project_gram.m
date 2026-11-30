function K=project_gram(W,Q)
U=W*Q;K=W-U*Q'-Q*U'+Q*(Q'*U)*Q';K=(K+K')/2;
end
