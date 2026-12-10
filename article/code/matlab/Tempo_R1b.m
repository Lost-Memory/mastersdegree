function Tempo_R1b
% =====================================================================
%  Tempo_R1 - tempo de execucao e paralelismo (revisao do artigo, dez/2026)
% =====================================================================
%  Rodar SOZINHO na maquina (nenhum outro processo pesado), depois dos
%  demais experimentos.
%   Parte A: custo de uma avaliacao (arredondamento + reparo + soma) por K,
%            em 1 thread: 2e5 genotipos aleatorios, 3 repeticoes.
%   Parte C: MO-MC-SHADE com avaliacao mestre-escravo sincrona: em cada
%            geracao os N*M vetores-tentativa sao gerados, avaliados por W
%            workers (parfor) e depois selecionados. Custo artificial por
%            avaliacao tau (espera ativa, simula uma avaliacao cara e
%            limitada por CPU). Orcamento fixo de E avaliacoes por execucao;
%            M em {1,4}; W em {1,2,4,8,12}; tau em {0, 1, 10} ms.
%            Mede tempo de parede total e por fase (gerar, avaliar,
%            selecionar) e a memoria do cliente e dos workers.
%  Saida: out_tempo/tempo_avaliacao.csv, out_tempo/tempo_paralelo.csv
% =====================================================================
SMOKE = ~isempty(getenv('T_SMOKE'));   % teste de fumaca: tamanhos minimos, outra pasta
if SMOKE, OUT = fullfile(pwd, 'out_tempo_smoke'); nX = 2e3; E = 2000; WL = [1 2]; TL = [0 1e-3];
else,     OUT = fullfile(pwd, 'out_tempo_b');     nX = 2e5; E = 20000; WL = [1 2 4 8 12]; TL = [0 1e-3 1e-2]; end
if ~exist(OUT, 'dir'), mkdir(OUT); end
diary(fullfile(OUT, 'log_tempo.txt')); diary on;
fprintf('=== Tempo_R1 | %s ===\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
dados = Dados();
maxNumCompThreads(1);
cpu = getenv('PROCESSOR_IDENTIFIER'); fprintf('CPU: %s | nucleos fisicos: %d\n', cpu, feature('numcores'));

%% Parte A: custo de uma avaliacao
fA = fopen(fullfile(OUT, 'tempo_avaliacao.csv'), 'w');
fprintf(fA, 'K,rep,n_aval,seg_total,us_por_aval,frac_reparadas,us_reparo_por_aval\n');
rng(1, 'twister'); X = randi(dados.nFornecedores, nX, dados.nVar) + (rand(nX, dados.nVar) - 0.5);
for K = [13 10 8 5 3 2]
    d = dados; d.K = K;
    for rep = 1:3
        t = tic; nrep = 0;
        for q = 1:size(X, 1), [~, ch] = Avalia(X(q,:), d, 0); nrep = nrep + ch; end
        tt = toc(t);
        % so o reparo (mesmos vetores, ja arredondados)
        G = max(1, min(round(X), d.nFornecedores)); t2 = tic;
        if K < d.nVar, for q = 1:size(G, 1), ApplyK_R0(G(q,:), d); end, end
        tr = toc(t2);
        fprintf(fA, '%d,%d,%d,%.6f,%.4f,%.6f,%.4f\n', K, rep, size(X,1), tt, 1e6*tt/size(X,1), nrep/size(X,1), 1e6*tr/size(X,1));
        fprintf('A: K=%2d rep %d: %.3f us/aval (reparo %.3f us/aval, %.1f%% reparadas)\n', K, rep, 1e6*tt/size(X,1), 1e6*tr/size(X,1), 100*nrep/size(X,1));
    end
end
fclose(fA);

%% Parte C: mestre-escravo sincrono
fC = fopen(fullfile(OUT, 'tempo_paralelo.csv'), 'w');
fprintf(fC, 'tau_ms,M,W,K,n_aval,geracoes,seg_total,seg_gerar,seg_avaliar,seg_selecionar,mem_cliente_MB,mem_worker_MB,hv_proxy\n');
N = 500; K = 5; d = dados; d.K = K;
for W = WL
    delete(gcp('nocreate'));
    if W > 1, parpool(W); end
    for tau = TL
        for M = [1 4]
            par = struct('nPop', N, 'M', M, 'H', round(N/3), 'c', 0.1, 'nRep', 500, 'MaxIt', E/(N*M));
            rng(1, 'twister');
            R = RunMCSHADE_par(d, par, W, tau);
            [mc, mw] = Memorias(W);
            fprintf(fC, '%g,%d,%d,%d,%d,%d,%.4f,%.4f,%.4f,%.4f,%.1f,%.1f,%d\n', 1e3*tau, M, W, K, R.nfe, par.MaxIt, ...
                    R.total, R.gerar, R.avaliar, R.selecionar, mc, mw, size(R.C, 1));
            fprintf('C: tau=%5.1f ms M=%d W=%2d: %.2f s (gerar %.2f, avaliar %.2f, selecionar %.2f)\n', 1e3*tau, M, W, R.total, R.gerar, R.avaliar, R.selecionar);
        end
    end
end
fclose(fC);
delete(gcp('nocreate'));
fprintf('=== CONCLUIDO %s ===\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
diary off;
end

function [mc, mw] = Memorias(W)
u = memory; mc = u.MemUsedMATLAB / 2^20; mw = NaN;
if W > 1
    f = parfevalOnAll(@MemWorker, 1); v = fetchOutputs(f); mw = mean(v);
end
end

function m = MemWorker()
u = memory; m = u.MemUsedMATLAB / 2^20;
end

% ---------------------------------------------------------------------
function R = RunMCSHADE_par(dados, params, W, tau)
% MO-MC-SHADE com as mesmas regras de Revisao_R1/RunDE (ctpb, shade, mid),
% mas com a geracao inteira de vetores-tentativa avaliada de uma vez.
t0 = tic; nVar = dados.nVar; lb = 1; ub = dados.nFornecedores;
N = params.nPop; M = params.M; H = params.H; c = params.c;
tg = 0; te = 0; ts = 0; nfe = 0;
if W > 1, dc = parallel.pool.Constant(dados); else, dc = dados; end   % dados enviados uma vez aos workers
X = zeros(N, nVar); for i = 1:N, X(i,:) = round(unifrnd(lb, ub, [1 nVar])); end
t = tic; F = AvaliaLote(X, dc, W, tau); te = te + toc(t); nfe = nfe + N;
t = tic;
nd = ~isdom2(F); [RC, RX] = repUpd(zeros(0,2), zeros(0,nVar), F(nd,:), X(nd,:), params.nRep);
bufCr = 0.5*ones(H,1); bufF = 0.5*ones(H,1); hPos = 1; pmax = max(2, floor(0.2*N));
ts = ts + toc(t);
for it = 1:params.MaxIt
    t = tic;
    rk = ndrank2(F); cd = crowd2(F, rk); [~, ordem] = sortrows([rk, -cd]);
    rIdx = randi(H); muCr = bufCr(rIdx); muF = bufF(rIdx);
    rngObj = max(F, [], 1) - min(F, [], 1); rngObj(rngObj == 0) = 1;
    U = zeros(N*M, nVar); Fi = zeros(N,1); Cri = zeros(N,1);
    for i = 1:N
        Cri(i) = min(1, max(0, muCr + 0.1*randn));
        f = 0; while f <= 0, f = muF + 0.1*tan(pi*(rand - 0.5)); end; Fi(i) = min(f, 1);
        pb = ordem(randi(randi([2, pmax])));
        for m = 1:M
            rr = DistinctIdx(N, i, 2);
            v = X(i,:) + Fi(i)*(X(pb,:) - X(i,:) + X(rr(1),:) - X(rr(2),:));
            lo = v < lb; v(lo) = (lb + X(i,lo))/2; hi = v > ub; v(hi) = (ub + X(i,hi))/2;
            u = X(i,:); jr = randi(nVar); msk = rand(1, nVar) <= Cri(i); msk(jr) = true;
            u(msk) = v(msk); U((i-1)*M + m, :) = round(u);
        end
    end
    tg = tg + toc(t);
    t = tic; FU = AvaliaLote(U, dc, W, tau); te = te + toc(t); nfe = nfe + N*M;
    t = tic;
    SF = []; SCr = []; Sd = []; newX = X; newF = F; ovX = zeros(0, nVar); ovF = zeros(0, 2);
    for i = 1:N
        rows = (i-1)*M + (1:M); Zc = FU(rows, :);
        dp = all(Zc <= F(i,:), 2) & any(Zc < F(i,:), 2);
        if any(dp), cand = find(dp); else, cand = (1:M)'; end
        sub = Zc(cand, :); ndc = cand(~isdom2(sub)); w = ndc(randi(numel(ndc)));
        zw = Zc(w, :); uw = U(rows(w), :);
        if all(zw <= F(i,:)) && any(zw < F(i,:))
            SF(end+1,1) = Fi(i); SCr(end+1,1) = Cri(i); Sd(end+1,1) = norm((F(i,:) - zw) ./ rngObj); %#ok<AGROW>
            newX(i,:) = uw; newF(i,:) = zw;
        elseif ~(all(F(i,:) <= zw) && any(F(i,:) < zw))
            ovX(end+1,:) = uw; ovF(end+1,:) = zw; %#ok<AGROW>
        end
    end
    if ~isempty(SF) && sum(Sd) > 0
        bufCr(hPos) = muCr*(1-c) + c*sum(Sd.*SCr)/sum(Sd);
        bufF(hPos)  = muF*(1-c)  + c*sum(SF.^2)/max(1e-12, sum(SF));
        hPos = hPos + 1; if hPos > H, hPos = 1; end
    end
    PX = [newX; ovX]; PF = [newF; ovF];
    rk = ndrank2(PF); cd = crowd2(PF, rk); [~, o] = sortrows([rk, -cd]); o = o(1:N);
    X = PX(o,:); F = PF(o,:);
    [RC, RX] = repUpd(RC, RX, PF(rk == 1,:), PX(rk == 1,:), params.nRep);
    ts = ts + toc(t);
end
R = struct('C', RC, 'X', RX, 'nfe', nfe, 'total', toc(t0), 'gerar', tg, 'avaliar', te, 'selecionar', ts);
end

function F = AvaliaLote(X, dc, W, tau)
n = size(X, 1); F = zeros(n, 2);
if W > 1
    parfor q = 1:n
        F(q,:) = Avalia(X(q,:), dc.Value, tau);
    end
else
    for q = 1:n
        F(q,:) = Avalia(X(q,:), dc, tau);
    end
end
end

function [z, ch] = Avalia(x, dados, tau)
if tau > 0, t = tic; while toc(t) < tau, end, end   % custo artificial (espera ativa)
nVar = dados.nVar; idx = max(1, min(round(x), dados.nFornecedores)); ch = false;
if dados.K < nVar
    i0 = idx; idx = ApplyK_R0(idx, dados); ch = any(idx ~= i0);
end
lin = sub2ind([nVar dados.nFornecedores], 1:nVar, idx);
z = [sum(dados.MatrizCustos(lin)), sum(dados.MatrizGWP(lin))];
end

function idx = ApplyK_R0(idx, dados)
    [u, ~, j] = unique(idx); nu = numel(u);
    if nu <= dados.K, return; end
    cnt = accumarray(j(:), 1)';
    while nu > dados.K
        [~, mi] = min(cnt); drop = u(mi);
        keep = u([1:mi-1, mi+1:nu]); ck = cnt([1:mi-1, mi+1:nu]);
        mats = find(idx == drop);
        [~, bi] = min(dados.Cn(mats, keep) + dados.Gn(mats, keep), [], 2);
        idx(mats) = keep(bi);
        ck = ck + accumarray(bi(:), 1, [nu-1 1])';
        u = keep; cnt = ck; nu = nu - 1;
    end
end

function dados = Dados()
    opts = detectImportOptions('Custos.csv'); opts.VariableNamingRule = 'preserve'; opts = setvartype(opts, opts.VariableNames(2:end), 'string'); tabCusto = readtable('Custos.csv', opts);
    optsGWP = detectImportOptions('GWP.csv'); optsGWP.VariableNamingRule = 'preserve'; optsGWP = setvartype(optsGWP, optsGWP.VariableNames(2:end), 'string'); tabGWP = readtable('GWP.csv', optsGWP);
    minHeight = min(height(tabCusto), height(tabGWP)); tabCusto = tabCusto(1:minHeight, :); tabGWP = tabGWP(1:minHeight, :);
    matCusto = str2double(strrep(tabCusto{:, 2:end}, ',', '.')); matGWP = str2double(strrep(tabGWP{:, 2:end}, ',', '.'));
    inval = any(isnan(matCusto), 2) | any(isnan(matGWP), 2); matCusto = matCusto(~inval, :); matGWP = matGWP(~inval, :);
    dados.nVar = size(matCusto, 1); dados.nFornecedores = width(tabCusto) - 1; dados.MatrizCustos = matCusto; dados.MatrizGWP = matGWP;
    rC = max(matCusto, [], 2) - min(matCusto, [], 2); rC(rC == 0) = 1;
    rG = max(matGWP, [], 2) - min(matGWP, [], 2); rG(rG == 0) = 1;
    dados.Cn = (matCusto - min(matCusto, [], 2)) ./ rC; dados.Gn = (matGWP - min(matGWP, [], 2)) ./ rG; dados.K = inf;
end

function r = DistinctIdx(N, excl, k)
    r = zeros(1, k);
    for a = 1:k
        cand = randi(N);
        while cand == excl || any(cand == r(1:a-1)), cand = randi(N); end
        r(a) = cand;
    end
end

function d = isdom2(F)
f1 = F(:,1); f2 = F(:,2);
D = (f1 <= f1.') & (f2 <= f2.') & ((f1 < f1.') | (f2 < f2.'));
d = any(D, 1).';
end

function r = ndrank2(C)
n = size(C, 1); r = zeros(n, 1); if n == 0, return; end
f1 = C(:,1); f2 = C(:,2);
D = (f1 <= f1.') & (f2 <= f2.') & ((f1 < f1.') | (f2 < f2.'));
cnt = sum(D, 1).'; rem = true(n, 1); cur = 1;
while any(rem)
    fr = rem & cnt == 0; r(fr) = cur; rem(fr) = false;
    cnt = cnt - sum(D(fr, :), 1).'; cur = cur + 1;
end
end

function cd = crowd2(C, r)
n = size(C, 1); cd = zeros(n, 1);
for f = 1:max(r)
    Fi = find(r == f); l = numel(Fi); if l == 0, continue; end
    if l <= 2, cd(Fi) = inf; continue; end
    for m = 1:2
        [cs, id] = sort(C(Fi, m)); Fs = Fi(id);
        cd(Fs(1)) = inf; cd(Fs(end)) = inf;
        if cs(end) == cs(1), continue; end
        cd(Fs(2:end-1)) = cd(Fs(2:end-1)) + (cs(3:end) - cs(1:end-2)) / (cs(end) - cs(1));
    end
end
end

function [RC, RX] = repUpd(RC, RX, nC, nX, nRep)
RC = [RC; nC]; RX = [RX; nX];
if isempty(RC), return; end
k = ~isdom2(RC); RC = RC(k,:); RX = RX(k,:);
[~, u] = unique(round(RC, 6), 'rows'); RC = RC(u,:); RX = RX(u,:);
if size(RC, 1) > nRep
    cd = crowd2(RC, ones(size(RC, 1), 1)); [~, o] = sort(cd, 'descend'); o = o(1:nRep);
    RC = RC(o,:); RX = RX(o,:);
end
end
