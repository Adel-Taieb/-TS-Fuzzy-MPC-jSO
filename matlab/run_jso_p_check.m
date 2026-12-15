% RUN_JSO_P_CHECK  Sensibilite de jSO au sens de variation du parametre p (le papier jSO est incoherent :
%   Eq.(1) croissant 0.125->0.25, texte "decroit de pmax a pmin"). Compare les deux variantes sur le benchmark.
%   Resultat -> jso_p_check.mat ; envoyer ce fichier pour l'annexe de l'article.
clear; clc;  dims = [10 30];  nRuns = 25;  nfeFactor = 2000;  ids = 101:108;
res = struct();
for d = 1:numel(dims)
    D = dims(d);  E = zeros(nRuns, numel(ids), 2);
    for q = 1:numel(ids)
        [f, fs, nm] = bench_fun(ids(q), D);
        for v = 1:2
            for r = 1:nRuns
                rng(7000 + r);
                o = struct('N', round(25*log(D)*sqrt(D)), 'maxNFE', nfeFactor*D, 'pDecreasing', v == 2);
                out = opt_jso(f, -100*ones(1,D), 100*ones(1,D), o);
                e = max(out.f - fs, 0);  if e < 1e-8, e = 0; end
                E(r,q,v) = e;
            end
        end
        pv = mwu_p(E(:,q,1), E(:,q,2));
        fprintf('D=%d %-24s p croissant: %.2e   p decroissant: %.2e   (Mann-Whitney p = %.3f)\n', D, nm, mean(E(:,q,1)), mean(E(:,q,2)), pv);
    end
    res(d).D = D;  res(d).E = E;
end
save jso_p_check.mat res
