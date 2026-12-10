function Revisao_R1x
% =====================================================================
%  Revisao_R1 - experimentos da revisao do artigo IEEE Access (dez/2026)
% =====================================================================
%  Harness unico para os grupos de experimentos pedidos pelos revisores.
%  Mantem o protocolo da validacao original (Estatistica_REO_V5 /
%  Ablacao_REO_V6): 30 sementes rng(s,'twister'), mesma populacao inicial
%  por semente, orcamento de 1.000.500 avaliacoes, reparo K Baldwiniano na
%  avaliacao, checkpoint por par (K, configuracao).
%
%  Grupos (variavel de ambiente R1_GROUP):
%    valid - reproducao bit a bit das execucoes publicadas (sementes 1-2)
%    comp  - competidores novos (SPEA2, SMS-EMOA, MOEA/D-DE, MOSaDE,
%            MO-SHADE canonico, MOPSO corrigido) + reexecucao com
%            genotipos de NSGA-II e MOEA/D (ex-MOEA/D-AV)
%    fat   - ablacao fatorial: mutacao {rand/1, current-to-pbest/1} x
%            controle {fixo, dithering, SHADE} x borda {corte, ponto medio}
%            x M {1, 4}
%    enc   - vies de codificacao: rotulos de fornecedor permutados ao acaso
%            por insumo (PERM) e ordenados por custo (SORT)
%    rep   - vies do reparo: regras alternativas e reparo Lamarckiano
%
%  Outras variaveis: R1_TECHS (subconjunto), R1_KLIST, R1_NSEEDS, R1_SEEDS,
%  R1_WORKERS, R1_OUT (pasta de saida; padrao out_<grupo>).
%
%  Diferencas em relacao ao codigo original (nenhuma altera resultados):
%   - ApplyK vetorizado (ApplyK_R0), identico ao original (auto-teste);
%   - CostFunction com contadores (avaliacoes, reparos, genes na borda,
%     histogramas de genotipo e fenotipo) que NAO consomem o gerador global;
%   - fenotipo reparado guardado junto do genotipo; instantaneos da frente
%     por numero de avaliacoes e por geracao.
% =====================================================================
clc;
GROUP  = getenvstr('R1_GROUP', 'valid');
NSEEDS = getenvnum('R1_NSEEDS', 30);
SEEDS  = getenvvec('R1_SEEDS', 1:NSEEDS);
KLIST  = getenvvec('R1_KLIST', [2 5 13]);
OUTDIR = fullfile(pwd, getenvstr('R1_OUT', ['out_' GROUP]));
if ~exist(OUTDIR, 'dir'), mkdir(OUTDIR); end
diary(fullfile(OUTDIR, 'log.txt')); diary on;
fprintf('=== Revisao_R1 | grupo %s | %s ===\n', GROUP, datestr(now, 'yyyy-mm-dd HH:MM:SS'));

CFG = configs(GROUP);
tsel = getenvcell('R1_TECHS', {});
if ~isempty(tsel)
    CFG = CFG(ismember({CFG.name}, tsel));
end
if strcmp(GROUP, 'rep'), KLIST = intersect(KLIST, [2 5]); end
INSTR = getenvnum('R1_INSTR', 1) ~= 0;   % contadores e histogramas de diagnostico na avaliacao
if strcmp(GROUP, 'tempo')
    % medicao de tempo: sementes 1 a 5, uma execucao por worker, avaliacao sem instrumentacao
    SEEDS = intersect(SEEDS, 1:5); INSTR = false; setenv('R1_WORKERS', '5');
end
SCALE = getenvnum('R1_SCALE', 1);   % so para teste de fumaca (NUNCA no experimento)
if SCALE < 1
    for ci = 1:numel(CFG)
        if isfield(CFG(ci).par, 'MaxIt'), CFG(ci).par.MaxIt = max(3, round(CFG(ci).par.MaxIt * SCALE)); end
        if isfield(CFG(ci).par, 'nOff'),  CFG(ci).par.nOff  = max(1500, round(CFG(ci).par.nOff * SCALE)); end
    end
    fprintf('*** TESTE DE FUMACA: orcamento x %.3f ***\n', SCALE);
end
fprintf('%d configuracoes | K = %s | sementes %s\n', numel(CFG), mat2str(KLIST), mat2str(SEEDS));
fprintf('%s\n', strjoin({CFG.name}, ', '));

dados = Dados_Processo_REO();
dados.instr = INSTR;
fprintf('Instrumentacao da avaliacao: %s\n', mat2str(INSTR));
selftest_domination();
selftest_applyK(dados);

nW = getenvnum('R1_WORKERS', max(1, min(feature('numcores') - 2, 12)));
pool = gcp('nocreate');
if isempty(pool) || pool.NumWorkers ~= nW
    delete(gcp('nocreate')); parpool(nW);
end
fprintf('Pool com %d workers.\n', nW);

nS = numel(SEEDS);
totalPairs = numel(KLIST) * numel(CFG); donePairs = 0; tExp = tic;
for K = KLIST
    d = dados; d.K = K;
    for ci = 1:numel(CFG)
        cfg = CFG(ci);
        ckpt = fullfile(OUTDIR, sprintf('ck_K%d_%s.mat', K, cfg.name));
        if exist(ckpt, 'file')
            fprintf('[pular] K=%2d %-26s\n', K, cfg.name); donePairs = donePairs + 1; continue;
        end
        fprintf('==> K=%2d %-26s %d sementes ... ', K, cfg.name, nS);
        fronts = cell(nS,1); genos = cell(nS,1); fenos = cell(nS,1); tempos = zeros(nS,1);
        nfe = zeros(nS,1); diags = cell(nS,1); snaps = cell(nS,1); traces = cell(nS,1);
        runner = cfg.runner; par = cfg.par; enc = cfg.enc; repair = cfg.repair;
        tPair = tic;
        parfor si = 1:nS
            s = SEEDS(si);
            rng(s, 'twister');
            dd = prepara_dados(d, enc, repair, s);
            CostFunction('reset', dd);
            R = run_config(runner, dd, par);
            ST = CostFunction('get', dd);
            fronts{si} = R.C; genos{si} = int16(R.X); fenos{si} = int16(R.P);
            tempos(si) = R.tt; nfe(si) = ST.nfe; snaps{si} = R.snaps; traces{si} = R.trace;
            diags{si} = rmfield(ST, 'rs');
        end
        seeds = SEEDS; name = cfg.name; %#ok<NASGU>
        save(ckpt, 'fronts', 'genos', 'fenos', 'tempos', 'nfe', 'diags', 'snaps', 'traces', ...
             'K', 'name', 'seeds', 'par', 'enc', 'repair', 'runner', '-v7');
        donePairs = donePairs + 1;
        eta = (toc(tExp) / donePairs) * (totalPairs - donePairs);
        fprintf('%.0f s | med N=%d | NFE %d-%d | ETA %.1f h\n', toc(tPair), ...
            round(median(cellfun(@(c) size(c,1), fronts))), min(nfe), max(nfe), eta/3600);
    end
end
fprintf('=== CONCLUIDO %s ===\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
diary off;
end

% =====================================================================
%  Configuracoes
% =====================================================================
function C = configs(group)
C = struct('name', {}, 'runner', {}, 'par', {}, 'enc', {}, 'repair', {});
B = 1e6;  % orcamento alem da populacao inicial (total 1.000.500)
switch group
    case 'valid'
        C(end+1) = mk('FAT_ctpb_shade_mid_M4', 'DE', fatpar('ctpb','shade','mid',4));
        C(end+1) = mk('FAT_rand1_dither_clip_M4', 'DE', fatpar('rand1','dither','clip',4));
        C(end+1) = mk('NSGA2', 'NSGA2', struct('MaxIt',2000,'nPop',500,'pCrossover',0.8,'pMutation',0.2,'lamarck',false));
        C(end+1) = mk('MOEAD_AV', 'MOEAD_AV', struct('MaxIt',2000,'nPopInit',500,'T',10));
    case 'comp'
        C(end+1) = mk('SPEA2', 'SPEA2', struct('MaxIt',B/500,'nPop',500,'nArc',500,'pc',0.9,'etac',20,'etam',20));
        C(end+1) = mk('SMSEMOA', 'SMSEMOA', struct('nPop',500,'nOff',B,'pc',0.9,'etac',20,'etam',20));
        C(end+1) = mk('MOEADDE', 'MOEADDE', struct('MaxIt',B/500,'nPop',500,'T',20,'delta',0.9,'nr',2,'F',0.5,'CR',1.0,'etam',20));
        C(end+1) = mk('MOSADE', 'MOSADE', struct('MaxIt',B/500,'nPop',500,'LP',50,'nRep',500));
        C(end+1) = mk('MOSHADE', 'MOSHADE', struct('MaxIt',B/500,'nPop',500,'H',100,'nRep',500));
        C(end+1) = mk('MOPSO_C', 'MOPSO_C', struct('MaxIt',1500,'nPop',500,'nRep',500,'w',1.0,'wdamp',0.99,'c1',1.5,'c2',1.5,'mu',0.5));
        C(end+1) = mk('NSGA2', 'NSGA2', struct('MaxIt',2000,'nPop',500,'pCrossover',0.8,'pMutation',0.2,'lamarck',false));
        C(end+1) = mk('MOEAD_AV', 'MOEAD_AV', struct('MaxIt',2000,'nPopInit',500,'T',10));
    case 'fat'
        muts = {'rand1','ctpb'}; ctrls = {'fixed','dither','shade'}; bnds = {'clip','mid'};
        for mm = [1 4]
            for a = 1:2, for b = 1:3, for q = 1:2
                nm = sprintf('FAT_%s_%s_%s_M%d', muts{a}, ctrls{b}, bnds{q}, mm);
                C(end+1) = mk(nm, 'DE', fatpar(muts{a}, ctrls{b}, bnds{q}, mm)); %#ok<AGROW>
            end, end, end
        end
    case 'enc'
        for e = {'perm','sort'}
            C(end+1) = mkx(['ENC_' e{1} '_MCSHADE_M4'], 'DE', fatpar('ctpb','shade','mid',4), e{1}, 'R0'); %#ok<AGROW>
            C(end+1) = mkx(['ENC_' e{1} '_MCDE_M4'], 'DE', fatpar('rand1','dither','clip',4), e{1}, 'R0'); %#ok<AGROW>
            C(end+1) = mkx(['ENC_' e{1} '_NSGA2'], 'NSGA2', struct('MaxIt',2000,'nPop',500,'pCrossover',0.8,'pMutation',0.2,'lamarck',false), e{1}, 'R0'); %#ok<AGROW>
        end
    case 'rep'
        for r = {'RW','RG','RR'}
            C(end+1) = mkx(['REP_' r{1} '_MCSHADE_M4'], 'DE', fatpar('ctpb','shade','mid',4), 'orig', r{1}); %#ok<AGROW>
            C(end+1) = mkx(['REP_' r{1} '_NSGA2'], 'NSGA2', struct('MaxIt',2000,'nPop',500,'pCrossover',0.8,'pMutation',0.2,'lamarck',false), 'orig', r{1}); %#ok<AGROW>
        end
        pl = fatpar('ctpb','shade','mid',4); pl.lamarck = true;
        C(end+1) = mkx('REP_LAM_MCSHADE_M4', 'DE', pl, 'orig', 'R0');
        C(end+1) = mkx('REP_LAM_NSGA2', 'NSGA2', struct('MaxIt',2000,'nPop',500,'pCrossover',0.8,'pMutation',0.2,'lamarck',true), 'orig', 'R0');
    case 'extra'
        % MC-MOPSO sobre o MOPSO corrigido: M*MaxIt = 1500 iguala o orcamento esperado do MOPSO_C
        C(end+1) = mk('MC_MOPSO_C', 'MC_MOPSO_C', struct('MaxIt',375,'nPop',500,'M',4,'nRep',500,'w',1.0,'wdamp',0.99^4,'c1',1.5,'c2',1.5,'mu',0.5,'nGrid',7));
        % parametros de Coello et al. (2004): w = 0,4 sem amortecimento, c1 = c2 = 1, grade de 30 divisoes
        C(end+1) = mk('MOPSO_STD', 'MOPSO_C', struct('MaxIt',1500,'nPop',500,'nRep',500,'w',0.4,'wdamp',1.0,'c1',1.0,'c2',1.0,'mu',0.5,'nGrid',30));
        % operadores de Deb et al. (2002)
        C(end+1) = mk('NSGA2_SBX', 'NSGA2_SBX', struct('MaxIt',B/500,'nPop',500,'pc',0.9,'etac',20,'etam',20));
        % vizinhanca e operadores de Zhang e Li (2007)
        C(end+1) = mk('MOEAD_SBX', 'MOEAD_SBX', struct('MaxIt',B/500,'nPop',500,'T',20,'pc',1.0,'etac',20,'etam',20));
    case 'congelada'
        % controles do fatorial (M = 1, midpoint): memoria congelada (c = 0), que mantem a amostragem
        % de F e Cr em torno de 0,5 sem aprendizado e consome os mesmos sorteios da celula com c = 0,1,
        % e F = 0,5 e Cr = 0,5 fixos, o ponto inicial da memoria sem o ruido da amostragem
        for a = {'rand1', 'ctpb'}
            p = fatpar(a{1}, 'shade', 'mid', 1); p.c = 0;
            C(end+1) = mk(['FAT_' a{1} '_shade0_mid_M1'], 'DE', p); %#ok<AGROW>
        end
        p = fatpar('rand1', 'fixed', 'mid', 1); p.Cr = 0.5;
        C(end+1) = mk('FAT_rand1_fixed05_mid_M1', 'DE', p);
    case 'repx'
        % (acrescentado em 08/12/2026) os dois lideres da comparacao com o reparo RW, para saber se a
        % classificacao dos algoritmos depende do reparo R0; mesmos parametros do grupo 'comp'
        C(end+1) = mkx('REP_RW_MOSHADE', 'MOSHADE', struct('MaxIt',B/500,'nPop',500,'H',100,'nRep',500), 'orig', 'RW');
        C(end+1) = mkx('REP_RW_MOSADE', 'MOSADE', struct('MaxIt',B/500,'nPop',500,'LP',50,'nRep',500), 'orig', 'RW');
    case 'tempo'
        C(end+1) = mk('FAT_ctpb_shade_mid_M4', 'DE', fatpar('ctpb','shade','mid',4));
        C(end+1) = mk('FAT_rand1_dither_clip_M4', 'DE', fatpar('rand1','dither','clip',4));
        C(end+1) = mk('FAT_rand1_fixed_clip_M1', 'DE', fatpar('rand1','fixed','clip',1));   % = GDE3
        C = [C, configs('comp')];
    otherwise
        error('Grupo desconhecido: %s', group);
end
end

function c = mk(nm, rn, p)
c = struct('name', nm, 'runner', rn, 'par', p, 'enc', 'orig', 'repair', 'R0');
end

function c = mkx(nm, rn, p, e, r)
c = struct('name', nm, 'runner', rn, 'par', p, 'enc', e, 'repair', r);
end

function p = fatpar(mut, ctrl, bnd, M)
% Celula do fatorial. Orcamento: 500 + MaxIt*500*M = 1.000.500 avaliacoes.
B = 1e6; H = round(500/3);
p = struct('MaxIt', B/(500*M), 'nPop', 500, 'M', M, 'mut', mut, 'ctrl', ctrl, 'bnd', bnd, ...
           'F', 0.5, 'Cr', 0.9, 'F_L', 0.3, 'F_U', 1.6, 'CrD', 0.85, 'H', H, 'c', 0.1, ...
           'nRep', 500, 'lamarck', false);
end

function dd = prepara_dados(d, enc, repair, s)
dd = d; dd.repair = repair; dd.repSeed = 7919 * s + 17;
switch enc
    case 'orig'
    case 'perm'
        rs = RandStream('mt19937ar', 'Seed', 104729 + s);   % fluxo proprio: nao toca o gerador global
        P = zeros(d.nVar, d.nFornecedores);
        for i = 1:d.nVar, P(i,:) = randperm(rs, d.nFornecedores); end
        dd.perm = P;
    case 'sort'
        [~, P] = sort(d.Cn, 2);  % genotipo 1 = fornecedor mais barato daquele insumo
        dd.perm = P;
    otherwise
        error('Codificacao desconhecida: %s', enc);
end
end

function R = run_config(runner, d, par)
switch runner
    case 'DE',       R = RunDE(d, par);
    case 'NSGA2',    R = RunNSGA2(d, par);
    case 'MOEAD_AV', R = RunMOEAD_AV(d, par);
    case 'MOPSO_C',  R = RunMOPSO_C(d, par);
    case 'SPEA2',    R = RunSPEA2(d, par);
    case 'SMSEMOA',  R = RunSMSEMOA(d, par);
    case 'MOEADDE',  R = RunMOEADDE(d, par);
    case 'MOSADE',   R = RunMOSaDE(d, par);
    case 'MOSHADE',  R = RunMOSHADE(d, par);
    case 'MC_MOPSO_C', R = RunMC_MOPSO_C(d, par);
    case 'NSGA2_SBX',  R = RunNSGA2_SBX(d, par);
    case 'MOEAD_SBX',  R = RunMOEAD_SBX(d, par);
    otherwise, error('Runner desconhecido: %s', runner);
end
end

% =====================================================================
%  Avaliacao instrumentada e reparo
% =====================================================================
function [z, idx] = CostFunction(x, dados)
% Avaliacao de uma solucao. Igual a original (arredonda, limita, repara se
% K < nVar, soma custo e GWP), com contadores que nao consomem o gerador
% global. Chamadas de controle: CostFunction('reset', d), ('get', d),
% ('nfe', d).
persistent ST
nF = dados.nFornecedores;
if ischar(x)
    switch x
        case 'reset'
            ST = struct('nfe', 0, 'nrep', 0, 'nchg', 0, 'nbnd', 0, ...
                        'hgeno', zeros(nF, 1), 'hfeno', zeros(nF, 1), 'hrepin', zeros(nF, 1), ...
                        'rs', RandStream('mt19937ar', 'Seed', dados.repSeed));
            z = [];
        case 'get', z = ST;
        case 'nfe', z = ST.nfe;
    end
    return
end
nVar = dados.nVar;
g = max(1, min(round(x), nF));
ST.nfe = ST.nfe + 1;
if dados.instr
    ST.nbnd = ST.nbnd + sum(g == 1 | g == nF);
    ST.hgeno = ST.hgeno + accumarray(g(:), 1, [nF 1]);
end
if isfield(dados, 'perm')
    idx = dados.perm(sub2ind([nVar nF], 1:nVar, g));
else
    idx = g;
end
if dados.K < nVar
    idx0 = idx;
    switch dados.repair
        case 'R0', idx = ApplyK_R0(idx, dados);
        case 'RW', idx = ApplyK_RW(idx, dados, ST.rs);
        case 'RG', idx = ApplyK_RG(idx, dados);
        case 'RR', idx = ApplyK_RR(idx, dados, ST.rs);
    end
    if dados.instr
        ch = idx ~= idx0;
        if any(ch)
            ST.nrep = ST.nrep + 1; ST.nchg = ST.nchg + sum(ch);
            ST.hrepin = ST.hrepin + accumarray(idx(ch)', 1, [nF 1]);
        end
    end
end
if dados.instr, ST.hfeno = ST.hfeno + accumarray(idx(:), 1, [nF 1]); end
lin = sub2ind([nVar nF], 1:nVar, idx);
z = [sum(dados.MatrizCustos(lin)); sum(dados.MatrizGWP(lin))];
end

function idx = ApplyK_orig(idx, dados)
% Reparo ORIGINAL (verbatim de Estatistica_REO_V5.m), usado so no auto-teste.
    K = dados.K;
    u = unique(idx);
    while numel(u) > K
        counts = arrayfun(@(s) sum(idx == s), u);
        [~, mi] = min(counts); drop = u(mi);
        keep = u(u ~= drop);
        mats = find(idx == drop);
        for m = mats
            sc = dados.Cn(m, keep) + dados.Gn(m, keep);
            [~, bi] = min(sc); idx(m) = keep(bi);
        end
        u = unique(idx);
    end
end

function idx = ApplyK_R0(idx, dados)
% Reparo original, vetorizado: retira o fornecedor menos usado (empate: menor
% indice) e reatribui cada insumo afetado ao remanescente de menor Cn+Gn
% (empate: menor indice). Resultado identico a ApplyK_orig.
    [u, ~, j] = unique(idx);
    nu = numel(u);
    if nu <= dados.K, return; end
    cnt = accumarray(j(:), 1)';
    while nu > dados.K
        [~, mi] = min(cnt);
        drop = u(mi);
        keep = u([1:mi-1, mi+1:nu]); ck = cnt([1:mi-1, mi+1:nu]);
        mats = find(idx == drop);
        [~, bi] = min(dados.Cn(mats, keep) + dados.Gn(mats, keep), [], 2);
        idx(mats) = keep(bi);
        ck = ck + accumarray(bi(:), 1, [nu-1 1])';
        u = keep; cnt = ck; nu = nu - 1;
    end
end

function idx = ApplyK_RW(idx, dados, rs)
% Variante RW: igual a R0, mas a reatribuicao usa w*Cn + (1-w)*Gn com
% w ~ U(0,1) sorteado por avaliacao (fluxo proprio).
    [u, ~, j] = unique(idx);
    nu = numel(u);
    if nu <= dados.K, return; end
    w = rand(rs);
    cnt = accumarray(j(:), 1)';
    while nu > dados.K
        [~, mi] = min(cnt);
        drop = u(mi);
        keep = u([1:mi-1, mi+1:nu]); ck = cnt([1:mi-1, mi+1:nu]);
        mats = find(idx == drop);
        [~, bi] = min(w*dados.Cn(mats, keep) + (1-w)*dados.Gn(mats, keep), [], 2);
        idx(mats) = keep(bi);
        ck = ck + accumarray(bi(:), 1, [nu-1 1])';
        u = keep; cnt = ck; nu = nu - 1;
    end
end

function idx = ApplyK_RG(idx, dados)
% Variante RG: retira o fornecedor cuja remocao menos piora Cn+Gn
% (reatribuindo como em R0); empate: menor indice.
    u = unique(idx);
    while numel(u) > dados.K
        nu = numel(u); perda = zeros(1, nu); best = cell(1, nu);
        for a = 1:nu
            keep = u([1:a-1, a+1:nu]);
            mats = find(idx == u(a));
            [v, bi] = min(dados.Cn(mats, keep) + dados.Gn(mats, keep), [], 2);
            perda(a) = sum(v) - sum(dados.Cn(sub2ind(size(dados.Cn), mats, idx(mats))) + ...
                                   dados.Gn(sub2ind(size(dados.Gn), mats, idx(mats))));
            best{a} = keep(bi);
        end
        [~, a] = min(perda);
        idx(idx == u(a)) = best{a};
        u = u([1:a-1, a+1:nu]);
    end
end

function idx = ApplyK_RR(idx, dados, rs)
% Variante RR: retira um fornecedor ao acaso e reatribui cada insumo afetado
% a um remanescente ao acaso (reparo sem informacao; fluxo proprio).
    u = unique(idx);
    while numel(u) > dados.K
        nu = numel(u); a = randi(rs, nu);
        keep = u([1:a-1, a+1:nu]);
        mats = find(idx == u(a));
        idx(mats) = keep(randi(rs, nu - 1, 1, numel(mats)));
        u = keep;
    end
end

function selftest_applyK(dados)
rng(2468, 'twister');
nF = dados.nFornecedores; nV = dados.nVar; nT = 0;
for K = [1 2 3 5 8 12]
    d = dados; d.K = K;
    for t = 1:4000
        switch mod(t, 4)
            case 0, x = randi(nF, 1, nV);
            case 1, x = randi(6, 1, nV);             % muitos empates de uso
            case 2, x = randi([495 500], 1, nV);
            case 3, x = randi(20, 1, nV) * 25;
        end
        a = ApplyK_orig(x, d); b = ApplyK_R0(x, d);
        if ~isequal(a, b), error('AUTO-TESTE ApplyK_R0 FALHOU (K=%d): %s', K, mat2str(x)); end
        nT = nT + 1;
    end
end
fprintf('Auto-teste ApplyK_R0 = original: OK (%d vetores).\n', nT);
end

function dados = Dados_Processo_REO()
% Leitura identica a Estatistica_REO_V5.m.
    opts = detectImportOptions('Custos.csv'); opts.VariableNamingRule = 'preserve'; opts = setvartype(opts, opts.VariableNames(2:end), 'string'); tabCusto = readtable('Custos.csv', opts);
    if ~isfile('GWP.csv'), error('GWP.csv nao encontrado.'); end
    optsGWP = detectImportOptions('GWP.csv'); optsGWP.VariableNamingRule = 'preserve'; optsGWP = setvartype(optsGWP, optsGWP.VariableNames(2:end), 'string'); tabGWP = readtable('GWP.csv', optsGWP);
    minHeight = min(height(tabCusto), height(tabGWP)); tabCusto = tabCusto(1:minHeight, :); tabGWP = tabGWP(1:minHeight, :);
    matCusto = str2double(strrep(tabCusto{:, 2:end}, ',', '.')); matGWP = str2double(strrep(tabGWP{:, 2:end}, ',', '.'));
    linhasInvalidas = any(isnan(matCusto), 2) | any(isnan(matGWP), 2); matCusto = matCusto(~linhasInvalidas, :); matGWP = matGWP(~linhasInvalidas, :);
    dados.nVar = size(matCusto, 1); dados.nFornecedores = width(tabCusto) - 1; dados.MatrizCustos = matCusto; dados.MatrizGWP = matGWP;
    rangeC = max(matCusto, [], 2) - min(matCusto, [], 2); rangeC(rangeC == 0) = 1;
    rangeG = max(matGWP,   [], 2) - min(matGWP,   [], 2); rangeG(rangeG == 0) = 1;
    dados.Cn = (matCusto - min(matCusto, [], 2)) ./ rangeC;
    dados.Gn = (matGWP   - min(matGWP,   [], 2)) ./ rangeG;
    dados.K = inf; dados.repair = 'R0'; dados.repSeed = 1;
end

% =====================================================================
%  Instantaneos da aproximacao (por avaliacoes e por geracao)
% =====================================================================
function S = snap_init()
S = struct('nfeT', [1e4 2.5e4 5e4 1e5 2.5e5 5e5 7.5e5 1e6], 'nfeC', {cell(1, 8)}, ...
           'genT', [10 25 50 100 125 200 250 500 1000 2000], 'genC', {cell(1, 10)}, 'genNfe', zeros(1, 10));
end

function S = snap_take(S, gen, C, dados)
nfe = CostFunction('nfe', dados);
for k = 1:numel(S.nfeT)
    if isempty(S.nfeC{k}) && nfe >= S.nfeT(k), S.nfeC{k} = C; end
end
k = find(S.genT == gen, 1);
if ~isempty(k), S.genC{k} = C; S.genNfe(k) = nfe; end
end

% =====================================================================
%  DE multiobjetivo unificado (fatorial). Com (ctpb, shade, mid) reproduz
%  RunMO_MCSHADE e com (rand1, dither, clip) reproduz RunMO_MCDE bit a bit:
%  a ordem dos sorteios e a mesma das funcoes originais.
% =====================================================================
function R = RunDE(dados, params)
    t0 = tic; nVar = dados.nVar; VarMin = 1; VarMax = dados.nFornecedores; VarSize = [1 nVar];
    N = params.nPop; M = params.M; H = max(2, params.H); c = params.c;
    usaPB = strcmp(params.mut, 'ctpb'); ctrl = params.ctrl; usaMed = strcmp(params.bnd, 'mid');
    usaSH = strcmp(ctrl, 'shade');
    empty.Position = []; empty.Cost = []; empty.Feno = []; empty.IsDominated = false; empty.Rank = []; empty.CrowdingDistance = [];
    pop = repmat(empty, N, 1);
    for i = 1:N
        pop(i).Position = round(unifrnd(VarMin, VarMax, VarSize));
        [pop(i).Cost, pop(i).Feno] = CostFunction(pop(i).Position, dados);
        if params.lamarck, pop(i).Position = pop(i).Feno; end
    end
    popIni = NonDominatedSort(pop);
    rep = UpdateRepositorio(repmat(empty, 0, 1), popIni([popIni.Rank] == 1), params.nRep);
    bufCr = 0.5*ones(H, 1); bufF = 0.5*ones(H, 1); hPos = 1;
    S = snap_init();
    tr = struct('succ', zeros(params.MaxIt, 1), 'nonD', zeros(params.MaxIt, 1), 'muF', zeros(params.MaxIt, 1), ...
                'muCr', zeros(params.MaxIt, 1), 'nbndMut', zeros(params.MaxIt, 1));
    pmax = max(2, floor(0.2*N));
    for it = 1:params.MaxIt
        if usaPB
            pop = NonDominatedSort(pop); pop = CalcCrowdingDistance(pop);
            [~, ordem] = sortrows([[pop.Rank]', -[pop.CrowdingDistance]']);
        end
        if usaSH
            rIdx = randi(H); mu_Cr = bufCr(rIdx); mu_F = bufF(rIdx);
            tr.muF(it) = mu_F; tr.muCr(it) = mu_Cr;
        end
        C_all = horzcat(pop.Cost)'; rngObj = max(C_all, [], 1) - min(C_all, [], 1); rngObj(rngObj == 0) = 1;
        S_F = []; S_Cr = []; S_d = []; nSucc = 0; nNonD = 0; nB = 0;
        overflow = repmat(empty, 0, 1); newPop = pop;
        for i = 1:N
            switch ctrl
                case 'shade'
                    Cr_i = min(1, max(0, mu_Cr + 0.1*randn));
                    F_i = 0; while F_i <= 0, F_i = mu_F + 0.1*tan(pi*(rand - 0.5)); end
                    F_i = min(F_i, 1);
                case 'dither'
                    F_i = params.F_L + rand*(params.F_U - params.F_L); Cr_i = params.CrD;
                otherwise
                    F_i = params.F; Cr_i = params.Cr;
            end
            if usaPB, psz = randi([2, pmax]); pb = ordem(randi(psz)); end
            filhos = repmat(empty, M, 1);
            for m = 1:M
                if usaPB
                    rr = DistinctIdx(N, i, 2);
                    v = pop(i).Position + F_i*(pop(pb).Position - pop(i).Position + pop(rr(1)).Position - pop(rr(2)).Position);
                else
                    r = DistinctIdx(N, i, 3);
                    v = pop(r(1)).Position + F_i*(pop(r(2)).Position - pop(r(3)).Position);
                end
                low = v < VarMin; high = v > VarMax; nB = nB + sum(low | high);
                if usaMed
                    v(low)  = (VarMin + pop(i).Position(low))/2;
                    v(high) = (VarMax + pop(i).Position(high))/2;
                else
                    v = min(max(v, VarMin), VarMax);
                end
                u = pop(i).Position; jrand = randi(nVar);
                cmask = rand(VarSize) <= Cr_i; cmask(jrand) = true;
                u(cmask) = v(cmask); u = round(u);
                filhos(m).Position = u; [filhos(m).Cost, filhos(m).Feno] = CostFunction(u, dados);
                if params.lamarck, filhos(m).Position = filhos(m).Feno; end
            end
            w = PreSelecaoMO(filhos, pop(i));
            if Dominates(w.Cost, pop(i).Cost)
                nSucc = nSucc + 1;
                if usaSH
                    dvec = (pop(i).Cost(:).' - w.Cost(:).') ./ rngObj;
                    S_F(end+1, 1) = F_i; S_Cr(end+1, 1) = Cr_i; S_d(end+1, 1) = norm(dvec); %#ok<AGROW>
                end
                newPop(i) = w;
            elseif ~Dominates(pop(i).Cost, w.Cost)
                nNonD = nNonD + 1;
                overflow(end+1, 1) = w; %#ok<AGROW>
            end
        end
        if usaSH && ~isempty(S_F) && sum(S_d) > 0
            CrW = sum(S_d .* S_Cr) / sum(S_d);
            FLeh = sum(S_F.^2) / max(1e-12, sum(S_F));
            bufCr(hPos) = mu_Cr*(1 - c) + c*CrW;
            bufF(hPos)  = mu_F *(1 - c) + c*FLeh;
            hPos = hPos + 1; if hPos > H, hPos = 1; end
        end
        tr.succ(it) = nSucc; tr.nonD(it) = nNonD; tr.nbndMut(it) = nB;
        pool_ = [newPop; overflow];
        pool_ = NonDominatedSort(pool_); pool_ = CalcCrowdingDistance(pool_);
        pop = SortAndTruncateNSGA2(pool_, N);
        rep = UpdateRepositorio(rep, pool_([pool_.Rank] == 1), params.nRep);
        S = snap_take(S, it, costs_of(rep), dados);
    end
    tr.bufF = bufF; tr.bufCr = bufCr;
    R = pack(rep, toc(t0), S, tr);
end

% =====================================================================
%  NSGA-II (verbatim do original; acrescenta fenotipo, opcao Lamarckiana
%  e instantaneos, sem alterar a sequencia de sorteios)
% =====================================================================
function R = RunNSGA2(dados, params)
    t0 = tic; nVar = dados.nVar; VarMin = 1; VarMax = dados.nFornecedores; VarSize = [1 nVar];
    empty.Position = []; empty.Cost = []; empty.Feno = []; empty.IsDominated = false; empty.Rank = []; empty.CrowdingDistance = []; pop = repmat(empty, params.nPop, 1);
    for i = 1:params.nPop
        pop(i).Position = round(unifrnd(VarMin, VarMax, VarSize)); [pop(i).Cost, pop(i).Feno] = CostFunction(pop(i).Position, dados);
        if params.lamarck, pop(i).Position = pop(i).Feno; end
    end
    pop = NonDominatedSort(pop); pop = CalcCrowdingDistance(pop);
    S = snap_init();
    for it = 1:params.MaxIt
        popc = repmat(empty, params.nPop, 1);
        for i = 1:2:params.nPop
            p1 = TournamentSelection(pop); p2 = TournamentSelection(pop);
            if rand < params.pCrossover, mask = rand(VarSize) > 0.5; popc(i).Position = pop(p1).Position; popc(i).Position(mask) = pop(p2).Position(mask); popc(i+1).Position = pop(p2).Position; popc(i+1).Position(mask) = pop(p1).Position(mask); else, popc(i).Position = pop(p1).Position; popc(i+1).Position = pop(p2).Position; end
            if rand < params.pMutation, popc(i).Position = Mutate(popc(i).Position, 0.1, VarMin, VarMax); end; if rand < params.pMutation, popc(i+1).Position = Mutate(popc(i+1).Position, 0.1, VarMin, VarMax); end
            popc(i).Position = round(popc(i).Position); popc(i+1).Position = round(popc(i+1).Position);
            [popc(i).Cost, popc(i).Feno] = CostFunction(popc(i).Position, dados); [popc(i+1).Cost, popc(i+1).Feno] = CostFunction(popc(i+1).Position, dados);
            if params.lamarck, popc(i).Position = popc(i).Feno; popc(i+1).Position = popc(i+1).Feno; end
            popc(i).IsDominated = false; popc(i+1).IsDominated = false;
        end
        popTotal = [pop; popc]; popTotal = NonDominatedSort(popTotal); popTotal = CalcCrowdingDistance(popTotal); pop = SortAndTruncateNSGA2(popTotal, params.nPop);
        S = snap_take(S, it, costs_of(pop([pop.Rank] == 1)), dados);
    end
    R = pack(pop([pop.Rank] == 1), toc(t0), S, struct());
end

% =====================================================================
%  MOEA/D (ex-"MOEA/D-AV"; verbatim; com N inicial = 500 a regra de
%  adaptacao do tamanho nunca dispara)
% =====================================================================
function R = RunMOEAD_AV(dados, params)
    t0 = tic; nVar = dados.nVar; VarMin = 1; VarMax = dados.nFornecedores; VarSize = [1 nVar]; nObj = 2; N = params.nPopInit; W = zeros(N, nObj);
    for i = 1:N, W(i, 1) = (i-1)/(N-1); W(i, 2) = 1 - W(i, 1); end; T = min(params.T, N); sp = struct('V', [], 'Neighbors', []); sp = repmat(sp, N, 1);
    for i = 1:N, D = pdist2(W(i,:), W); [~, idx] = sort(D); sp(i).Neighbors = idx(1:T); end; empty_ind.Position = []; empty_ind.Cost = []; empty_ind.IsDominated = false; pop = repmat(empty_ind, N, 1); z = inf(nObj, 1);
    for i = 1:N, pop(i).Position = round(unifrnd(VarMin, VarMax, VarSize)); pop(i).Cost = CostFunction(pop(i).Position, dados); z = min(z, pop(i).Cost); end; EP = pop;
    S = snap_init(); nAdapt = 0;
    for it = 1:params.MaxIt
        for i = 1:N
            neighbors = sp(i).Neighbors; p1 = neighbors(randi(T)); p2 = neighbors(randi(T)); y = empty_ind; y.Position = pop(p1).Position; mask = rand(VarSize) > 0.5; y.Position(mask) = pop(p2).Position(mask); y.Position = round(Mutate(y.Position, 0.1, VarMin, VarMax));
            y.Cost = CostFunction(y.Position, dados); y.IsDominated = false; z = min(z, y.Cost);
            for j = 1:T, k = neighbors(j); if k <= size(W, 1) && k <= length(pop), g_old = max(W(k,:)' .* abs(pop(k).Cost - z)); g_new = max(W(k,:)' .* abs(y.Cost - z)); if g_new <= g_old, pop(k) = y; end; end; end
            EP = [EP; y]; %#ok<AGROW>
        end
        EP = DetermineDomination(EP); EP = EP(~[EP.IsDominated]); if ~isempty(EP), costs = round(horzcat(EP.Cost)', 4); [~, uniqueIdx] = unique(costs, 'rows'); EP = EP(uniqueIdx); end
        if mod(it, 20) == 0 && N > 5 && N < 500
            nAdapt = nAdapt + 1;
            if length(EP) > N * 0.5, N = N + round(N * 0.1); elseif length(EP) < N * 0.2, N = N - round(N * 0.1); end
            W = zeros(N, nObj); for i = 1:N, W(i, 1) = (i-1)/(N-1); W(i, 2) = 1 - W(i, 1); end; T = min(params.T, N); sp = repmat(struct('V', [], 'Neighbors', []), N, 1);
            for i = 1:N, D = pdist2(W(i,:), W); [~, idx] = sort(D); sp(i).Neighbors = idx(1:T); end
            if length(pop) < N, new_pop = repmat(empty_ind, N - length(pop), 1); for m = 1:length(new_pop), new_pop(m).Position = round(unifrnd(VarMin, VarMax, VarSize)); new_pop(m).Cost = CostFunction(new_pop(m).Position, dados); end; pop = [pop; new_pop]; else, pop = pop(1:N); end
        end
        S = snap_take(S, it, costs_of(EP), dados);
    end
    R = pack(EP, toc(t0), S, struct('nAdapt', nAdapt));
end

% =====================================================================
%  MOPSO corrigido: o repositorio original deixava de aceitar solucoes
%  novas ao encher (k = nRep - repCount = 0) e a poda por grade nunca era
%  executada. Aqui, como em Coello et al. (2004), todos os nao dominados
%  entram, os dominados saem e o excesso e podado pela grade. MaxIt = 1500
%  iguala o orcamento esperado (500 + 1500*500 + turbulencia ~ 1,0e6).
% =====================================================================
function R = RunMOPSO_C(dados, params)
    t0 = tic; nVar = dados.nVar; VarMin = 1; VarMax = dados.nFornecedores; VarSize = [1 nVar];
    ng = 7; if isfield(params, 'nGrid'), ng = params.nGrid; end
    empty.Position = []; empty.Velocity = []; empty.Cost = []; empty.Best.Position = []; empty.Best.Cost = []; empty.IsDominated = false; empty.GridIndex = []; empty.GridSubIndex = [];
    pop = repmat(empty, params.nPop, 1);
    for i = 1:params.nPop, pop(i).Position = unifrnd(VarMin, VarMax, VarSize); pop(i).Velocity = zeros(VarSize); pop(i).Cost = CostFunction(pop(i).Position, dados); pop(i).Best.Position = pop(i).Position; pop(i).Best.Cost = pop(i).Cost; end
    pop = DetermineDomination(pop); rep = pop(~[pop.IsDominated]);
    rep = dedup_struct(rep);
    while numel(rep) > params.nRep, Grid = CreateGrid(rep, numel(rep), ng, 0.1); for k = 1:numel(rep), rep(k) = FindGridIndex(rep(k), Grid); end; [rep, rc] = DeleteOneRepMember(rep, numel(rep), 2); rep = rep(1:rc); end
    Grid = CreateGrid(rep, numel(rep), ng, 0.1); for k = 1:numel(rep), rep(k) = FindGridIndex(rep(k), Grid); end
    w_atual = params.w; S = snap_init();
    for it = 1:params.MaxIt
        pm = (1 - (it-1)/(params.MaxIt-1))^(1/params.mu);
        for i = 1:params.nPop
            leader = SelectLeader(rep, numel(rep), 2);
            pop(i).Velocity = w_atual * pop(i).Velocity + params.c1 * rand(VarSize) .* (pop(i).Best.Position - pop(i).Position) + params.c2 * rand(VarSize) .* (leader.Position - pop(i).Position);
            pop(i).Position = min(max(pop(i).Position + pop(i).Velocity, VarMin), VarMax); pop(i).Cost = CostFunction(pop(i).Position, dados);
            if rand < pm
                newPos = Mutate(pop(i).Position, pm, VarMin, VarMax); newCost = CostFunction(newPos, dados);
                if Dominates(newCost, pop(i).Cost), pop(i).Position = newPos; pop(i).Cost = newCost; else, if ~Dominates(pop(i).Cost, newCost) && rand < 0.5, pop(i).Position = newPos; pop(i).Cost = newCost; end; end
            end
            if Dominates(pop(i).Cost, pop(i).Best.Cost), pop(i).Best.Position = pop(i).Position; pop(i).Best.Cost = pop(i).Cost; else, if ~Dominates(pop(i).Best.Cost, pop(i).Cost) && rand < 0.5, pop(i).Best.Position = pop(i).Position; pop(i).Best.Cost = pop(i).Cost; end; end
        end
        pop = DetermineDomination(pop); novos = pop(~[pop.IsDominated]);
        rep = [rep; novos]; rep = DetermineDomination(rep); rep = rep(~[rep.IsDominated]); %#ok<AGROW>
        rep = dedup_struct(rep);
        if numel(rep) > params.nRep
            Grid = CreateGrid(rep, numel(rep), ng, 0.1); for k = 1:numel(rep), rep(k) = FindGridIndex(rep(k), Grid); end
            rc = numel(rep);
            while rc > params.nRep, [rep, rc] = DeleteOneRepMember(rep, rc, 2); end
            rep = rep(1:rc);
        end
        Grid = CreateGrid(rep, numel(rep), ng, 0.1); for k = 1:numel(rep), rep(k) = FindGridIndex(rep(k), Grid); end
        w_atual = w_atual * params.wdamp;
        S = snap_take(S, it, costs_of(rep), dados);
    end
    R = pack(rep, toc(t0), S, struct());
end

% =====================================================================
%  MC-MOPSO sobre o MOPSO corrigido (grupo 'extra'). Cada particula sorteia
%  M velocidades candidatas (coeficientes aleatorios independentes; mesmo
%  lider, mesmo Pbest, mesma inercia), avalia as M posicoes e adota o
%  campeao escolhido por PreSelecaoMO contra a posicao atual; faz M
%  tentativas de turbulencia por particula e iteracao. MaxIt = 1500/M
%  iguala o orcamento esperado do MOPSO_C e wdamp = 0,99^M mantem o
%  decaimento da inercia por avaliacao. Repositorio igual ao do MOPSO_C.
% =====================================================================
function R = RunMC_MOPSO_C(dados, params)
    t0 = tic; nVar = dados.nVar; VarMin = 1; VarMax = dados.nFornecedores; VarSize = [1 nVar]; M = params.M;
    ng = 7; if isfield(params, 'nGrid'), ng = params.nGrid; end
    empty.Position = []; empty.Velocity = []; empty.Cost = []; empty.Best.Position = []; empty.Best.Cost = []; empty.IsDominated = false; empty.GridIndex = []; empty.GridSubIndex = [];
    pop = repmat(empty, params.nPop, 1);
    for i = 1:params.nPop, pop(i).Position = unifrnd(VarMin, VarMax, VarSize); pop(i).Velocity = zeros(VarSize); pop(i).Cost = CostFunction(pop(i).Position, dados); pop(i).Best.Position = pop(i).Position; pop(i).Best.Cost = pop(i).Cost; end
    pop = DetermineDomination(pop); rep = pop(~[pop.IsDominated]);
    rep = dedup_struct(rep);
    while numel(rep) > params.nRep, Grid = CreateGrid(rep, numel(rep), ng, 0.1); for k = 1:numel(rep), rep(k) = FindGridIndex(rep(k), Grid); end; [rep, rc] = DeleteOneRepMember(rep, numel(rep), 2); rep = rep(1:rc); end
    Grid = CreateGrid(rep, numel(rep), ng, 0.1); for k = 1:numel(rep), rep(k) = FindGridIndex(rep(k), Grid); end
    candEmpty = struct('Position', [], 'Velocity', [], 'Cost', [], 'IsDominated', false);
    w_atual = params.w; S = snap_init();
    for it = 1:params.MaxIt
        pm = (1 - (it-1)/(params.MaxIt-1))^(1/params.mu);
        for i = 1:params.nPop
            leader = SelectLeader(rep, numel(rep), 2);
            cand = repmat(candEmpty, M, 1);
            for m = 1:M
                vel = w_atual * pop(i).Velocity + params.c1 * rand(VarSize) .* (pop(i).Best.Position - pop(i).Position) + params.c2 * rand(VarSize) .* (leader.Position - pop(i).Position);
                posc = min(max(pop(i).Position + vel, VarMin), VarMax);
                cand(m).Position = posc; cand(m).Velocity = vel; cand(m).Cost = CostFunction(posc, dados);
            end
            wch = PreSelecaoMO(cand, pop(i));
            pop(i).Position = wch.Position; pop(i).Velocity = wch.Velocity; pop(i).Cost = wch.Cost;
            for tb = 1:M
                if rand < pm
                    newPos = Mutate(pop(i).Position, pm, VarMin, VarMax); newCost = CostFunction(newPos, dados);
                    if Dominates(newCost, pop(i).Cost), pop(i).Position = newPos; pop(i).Cost = newCost; else, if ~Dominates(pop(i).Cost, newCost) && rand < 0.5, pop(i).Position = newPos; pop(i).Cost = newCost; end; end
                end
            end
            if Dominates(pop(i).Cost, pop(i).Best.Cost), pop(i).Best.Position = pop(i).Position; pop(i).Best.Cost = pop(i).Cost; else, if ~Dominates(pop(i).Best.Cost, pop(i).Cost) && rand < 0.5, pop(i).Best.Position = pop(i).Position; pop(i).Best.Cost = pop(i).Cost; end; end
        end
        pop = DetermineDomination(pop); novos = pop(~[pop.IsDominated]);
        rep = [rep; novos]; rep = DetermineDomination(rep); rep = rep(~[rep.IsDominated]); %#ok<AGROW>
        rep = dedup_struct(rep);
        if numel(rep) > params.nRep
            Grid = CreateGrid(rep, numel(rep), ng, 0.1); for k = 1:numel(rep), rep(k) = FindGridIndex(rep(k), Grid); end
            rc = numel(rep);
            while rc > params.nRep, [rep, rc] = DeleteOneRepMember(rep, rc, 2); end
            rep = rep(1:rc);
        end
        Grid = CreateGrid(rep, numel(rep), ng, 0.1); for k = 1:numel(rep), rep(k) = FindGridIndex(rep(k), Grid); end
        w_atual = w_atual * params.wdamp;
        S = snap_take(S, it, costs_of(rep), dados);
    end
    R = pack(rep, toc(t0), S, struct());
end

% =====================================================================
%  NSGA-II com os operadores de Deb et al. (2002): torneio binario por
%  rank e distancia de aglomeracao, SBX (pc = 0,9, eta_c = 20) e mutacao
%  polinomial (eta_m = 20, pm = 1/n) em posicoes reais, arredondadas so na
%  avaliacao (como em SPEA2 e SMS-EMOA). Devolve os nao dominados da
%  populacao final.
% =====================================================================
function R = RunNSGA2_SBX(dados, params)
    t0 = tic; nVar = dados.nVar; lb = 1; ub = dados.nFornecedores; N = params.nPop; pm = 1/nVar;
    X = zeros(N, nVar); for i = 1:N, X(i,:) = round(unifrnd(lb, ub, [1 nVar])); end
    [F, P] = evalPop(X, dados);
    r = ndrank2(F); cd = crowd2(F, r);
    S = snap_init();
    for it = 1:params.MaxIt
        MP = zeros(N, nVar);
        for j = 1:N
            a = randi(N); b = randi(N);
            if r(b) < r(a) || (r(b) == r(a) && cd(b) > cd(a)), a = b; end
            MP(j, :) = X(a, :);
        end
        Y = zeros(N, nVar);
        for j = 1:2:N
            [c1, c2] = sbx(MP(j,:), MP(j+1,:), params.pc, params.etac, lb, ub);
            Y(j,:) = polymut(c1, pm, params.etam, lb, ub); Y(j+1,:) = polymut(c2, pm, params.etam, lb, ub);
        end
        [FY, PY] = evalPop(Y, dados);
        UX = [X; Y]; UF = [F; FY]; UP = [P; PY];
        ru = ndrank2(UF); cu = crowd2(UF, ru);
        [~, o] = sortrows([ru, -cu]); o = o(1:N);
        X = UX(o,:); F = UF(o,:); P = UP(o,:); r = ru(o); cd = cu(o);
        S = snap_take(S, it, F(r == 1, :), dados);
    end
    k = r == 1;
    R = packM(F(k,:), X(k,:), P(k,:), toc(t0), S, struct());
end

% =====================================================================
%  MOEA/D com a vizinhanca e os operadores de Zhang e Li (2007): N vetores
%  de peso uniformes, T = 20, Tchebycheff (objetivos nao normalizados, como
%  no MOEA/D da comparacao), SBX entre dois vizinhos (pc = 1, eta_c = 20,
%  um dos dois filhos ao acaso) e mutacao polinomial (eta_m = 20, pm = 1/n)
%  em posicoes reais, arredondadas so na avaliacao; todo vizinho melhorado
%  e substituido; populacao externa ilimitada de nao dominados distintos,
%  reduzida uma vez por geracao, como no MOEA/D.
% =====================================================================
function R = RunMOEAD_SBX(dados, params)
    t0 = tic; nVar = dados.nVar; lb = 1; ub = dados.nFornecedores; N = params.nPop; T = params.T; pm = 1/nVar;
    W = zeros(N, 2); for i = 1:N, W(i, 1) = (i-1)/(N-1); W(i, 2) = 1 - W(i, 1); end
    B = zeros(N, T); for i = 1:N, D = pdist2(W(i,:), W); [~, idx] = sort(D); B(i,:) = idx(1:T); end
    X = zeros(N, nVar); for i = 1:N, X(i,:) = round(unifrnd(lb, ub, [1 nVar])); end
    [F, P] = evalPop(X, dados); z = min(F, [], 1);
    k = ~isdom2(F); EC = F(k,:); EX = X(k,:); EP = P(k,:);
    [~, u] = unique(round(EC, 4), 'rows'); EC = EC(u,:); EX = EX(u,:); EP = EP(u,:);
    S = snap_init();
    for it = 1:params.MaxIt
        NC = zeros(N, 2); NX = zeros(N, nVar); NP = zeros(N, nVar);
        for i = 1:N
            nb = B(i,:); a = nb(randi(T)); b = nb(randi(T));
            [c1, c2] = sbx(X(a,:), X(b,:), params.pc, params.etac, lb, ub);
            if rand < 0.5, y = c1; else, y = c2; end
            y = polymut(y, pm, params.etam, lb, ub);
            [fy, py] = CostFunction(y, dados); fy = fy.';
            z = min(z, fy);
            for j = nb
                if max(W(j,:) .* abs(fy - z)) <= max(W(j,:) .* abs(F(j,:) - z))
                    X(j,:) = y; F(j,:) = fy; P(j,:) = py;
                end
            end
            NC(i,:) = fy; NX(i,:) = y; NP(i,:) = py;
        end
        EC = [EC; NC]; EX = [EX; NX]; EP = [EP; NP]; %#ok<AGROW>
        k = ~isdom2(EC); EC = EC(k,:); EX = EX(k,:); EP = EP(k,:);
        [~, u] = unique(round(EC, 4), 'rows'); EC = EC(u,:); EX = EX(u,:); EP = EP(u,:);
        S = snap_take(S, it, EC, dados);
    end
    R = packM(EC, EX, EP, toc(t0), S, struct());
end

function rep = dedup_struct(rep)
if isempty(rep), return; end
costs = round(horzcat(rep.Cost)', 6); [~, u] = unique(costs, 'rows', 'stable'); rep = rep(u);
end

% =====================================================================
%  SPEA2 (Zitzler, Laumanns e Thiele, 2001). Populacao 500, arquivo 500,
%  aptidao por forca + densidade do k-esimo vizinho (k = floor(sqrt(n))),
%  truncamento iterativo do arquivo, torneio binario no arquivo, SBX + PM.
%  Distancias no espaco de objetivos normalizado pela faixa da uniao.
% =====================================================================
function R = RunSPEA2(dados, params)
    t0 = tic; nVar = dados.nVar; lb = 1; ub = dados.nFornecedores; N = params.nPop; Nb = params.nArc;
    X = zeros(N, nVar); for i = 1:N, X(i,:) = round(unifrnd(lb, ub, [1 nVar])); end
    [F, P] = evalPop(X, dados);
    AX = zeros(0, nVar); AF = zeros(0, 2); AP = zeros(0, nVar);
    S = snap_init(); pm = 1/nVar;
    for gen = 0:params.MaxIt
        UX = [X; AX]; UF = [F; AF]; UP = [P; AP];
        [fit, Z] = spea2_fitness(UF);
        nd = find(fit < 1);
        if numel(nd) <= Nb
            [~, o] = sort(fit); sel = o(1:min(Nb, numel(o)));
        else
            sel = nd(spea2_truncate(Z(nd, :), Nb));
        end
        AX = UX(sel, :); AF = UF(sel, :); AP = UP(sel, :); afit = fit(sel);
        S = snap_take(S, gen, AF(afit < 1, :), dados);
        if gen == params.MaxIt, break; end
        nA = size(AX, 1); MP = zeros(N, nVar);
        for j = 1:N
            a = randi(nA); b = randi(nA);
            if afit(b) < afit(a), a = b; end
            MP(j, :) = AX(a, :);
        end
        X = zeros(N, nVar);
        for j = 1:2:N
            [c1, c2] = sbx(MP(j,:), MP(j+1,:), params.pc, params.etac, lb, ub);
            X(j,:) = polymut(c1, pm, params.etam, lb, ub); X(j+1,:) = polymut(c2, pm, params.etam, lb, ub);
        end
        [F, P] = evalPop(X, dados);
    end
    k = afit < 1;
    R = packM(AF(k,:), AX(k,:), AP(k,:), toc(t0), S, struct());
end

function [fit, Z] = spea2_fitness(F)
n = size(F, 1);
f1 = F(:,1); f2 = F(:,2);
D = (f1 <= f1.') & (f2 <= f2.') & ((f1 < f1.') | (f2 < f2.'));   % D(i,j): i domina j
Sx = sum(D, 2);
Rr = double(D).' * Sx;
mn = min(F, [], 1); rg = max(F, [], 1) - mn; rg(rg == 0) = 1;
Z = (F - mn) ./ rg;
Dist = pdist2(Z, Z); Dist(1:n+1:end) = inf;
k = max(1, floor(sqrt(n)));
sk = mink(Dist, k, 2);
fit = Rr + 1 ./ (sk(:, k) + 2);
end

function keep = spea2_truncate(Z, Nkeep)
% Truncamento do SPEA2: remove, um a um, o individuo com a menor lista
% ordenada de distancias aos vizinhos (comparacao lexicografica).
n = size(Z, 1); alive = true(n, 1);
D = pdist2(Z, Z); D(1:n+1:end) = inf;
kk = min(6, n - 1);
[SD, NN] = mink(D, kk, 2);
for t = 1:(n - Nkeep)
    cand = find(alive);
    for col = 1:kk
        v = SD(cand, col); cand = cand(v == min(v));
        if numel(cand) == 1, break; end
    end
    if numel(cand) > 1
        full = sort(D(cand, alive), 2);
        [~, o] = sortrows(full); cand = cand(o(1));
    end
    alive(cand) = false;
    D(:, cand) = inf; D(cand, :) = inf;
    rows = find(alive & any(NN == cand, 2));
    if ~isempty(rows), [SD(rows, :), NN(rows, :)] = mink(D(rows, :), kk, 2); end
end
keep = find(alive);
end

% =====================================================================
%  SMS-EMOA (Beume, Naujoks e Emmerich, 2007): (mu+1) estacionario, pais ao
%  acaso, SBX + PM, descarte do ponto de menor contribuicao de hipervolume
%  na ultima frente (extremos preservados). Ranks mantidos incrementalmente.
% =====================================================================
function R = RunSMSEMOA(dados, params)
    t0 = tic; nVar = dados.nVar; lb = 1; ub = dados.nFornecedores; mu = params.nPop;
    X = zeros(mu, nVar); for i = 1:mu, X(i,:) = round(unifrnd(lb, ub, [1 nVar])); end
    [F, P] = evalPop(X, dados);
    rk = ndrank2(F);
    S = snap_init(); pm = 1/nVar; gen = 0;
    for t = 1:params.nOff
        a = randi(mu); b = randi(mu - 1); if b >= a, b = b + 1; end
        [c1, c2] = sbx(X(a,:), X(b,:), params.pc, params.etac, lb, ub);
        if rand < 0.5, ch = c1; else, ch = c2; end
        ch = polymut(ch, pm, params.etam, lb, ub);
        [fc, pc_] = CostFunction(ch, dados); fc = fc.';
        domBy = (F(:,1) <= fc(1)) & (F(:,2) <= fc(2)) & ((F(:,1) < fc(1)) | (F(:,2) < fc(2)));
        domC  = (fc(1) <= F(:,1)) & (fc(2) <= F(:,2)) & ((fc(1) < F(:,1)) | (fc(2) < F(:,2)));
        X = [X; ch]; F = [F; fc]; P = [P; pc_]; %#ok<AGROW>
        if any(domC)
            rk = ndrank2(F);
        else
            if any(domBy), rc = 1 + max(rk(domBy)); else, rc = 1; end
            rk = [rk; rc]; %#ok<AGROW>
        end
        v = max(rk); last = find(rk == v);
        if numel(last) == 1
            rem = last;
        else
            L = F(last, :); [Ls, o] = sortrows(L, [1 -2]); m = numel(o);
            cont = inf(m, 1);
            if m > 2, cont(2:m-1) = (Ls(3:m,1) - Ls(2:m-1,1)) .* (Ls(1:m-2,2) - Ls(2:m-1,2)); end
            if all(Ls(1,:) == Ls(2,:)), cont(1) = 0; end
            if all(Ls(m,:) == Ls(m-1,:)), cont(m) = 0; end
            [~, j] = min(cont); rem = last(o(j));
        end
        keepI = [1:rem-1, rem+1:mu+1];
        X = X(keepI,:); F = F(keepI,:); P = P(keepI,:); rk = rk(keepI);
        if mod(t, mu) == 0
            gen = gen + 1; S = snap_take(S, gen, F(rk == 1, :), dados);
        end
    end
    k = rk == 1;
    R = packM(F(k,:), X(k,:), P(k,:), toc(t0), S, struct());
end

% =====================================================================
%  MOEA/D-DE (Li e Zhang, 2009): Tchebycheff com objetivos normalizados
%  pelo ponto ideal e pelo nadir da populacao, T = 20, delta = 0,9, nr = 2,
%  DE/rand/1 com F = 0,5 e CR = 1,0 (r1 = i), reinicializacao aleatoria de
%  componentes fora dos limites e mutacao polinomial (eta = 20, pm = 1/n).
% =====================================================================
function R = RunMOEADDE(dados, params)
    t0 = tic; nVar = dados.nVar; lb = 1; ub = dados.nFornecedores; N = params.nPop; T = params.T;
    W = [(0:N-1)'/(N-1), 1 - (0:N-1)'/(N-1)]; W(W < 1e-6) = 1e-6;
    Dw = pdist2(W, W); [~, B] = sort(Dw, 2); B = B(:, 1:T);
    X = zeros(N, nVar); for i = 1:N, X(i,:) = round(unifrnd(lb, ub, [1 nVar])); end
    [F, P] = evalPop(X, dados);
    z = min(F, [], 1); S = snap_init(); pm = 1/nVar;
    for gen = 1:params.MaxIt
        zn = max(F, [], 1); sc = zn - z; sc(sc <= 0) = 1;
        for i = 1:N
            if rand < params.delta, Pool = B(i, :); else, Pool = 1:N; end
            r = Pool(randperm(numel(Pool), 2));
            v = X(i,:) + params.F * (X(r(1),:) - X(r(2),:));
            jr = randi(nVar); mask = rand(1, nVar) <= params.CR; mask(jr) = true;
            y = X(i,:); y(mask) = v(mask);
            out = y < lb | y > ub;
            if any(out), y(out) = lb + rand(1, nnz(out)) * (ub - lb); end
            y = polymut(y, pm, params.etam, lb, ub);
            [fy, py] = CostFunction(y, dados); fy = fy.';
            z = min(z, fy);
            c = 0; ordem = Pool(randperm(numel(Pool)));
            for j = ordem
                if c >= params.nr, break; end
                gy = max(W(j,:) .* abs(fy - z) ./ sc);
                gx = max(W(j,:) .* abs(F(j,:) - z) ./ sc);
                if gy <= gx, X(j,:) = y; F(j,:) = fy; P(j,:) = py; c = c + 1; end
            end
        end
        nd = ~isdom2(F);
        S = snap_take(S, gen, F(nd, :), dados);
    end
    nd = ~isdom2(F);
    [~, u] = unique(round(F(nd,:), 6), 'rows', 'stable'); id = find(nd); id = id(u);
    R = packM(F(id,:), X(id,:), P(id,:), toc(t0), S, struct());
end

% =====================================================================
%  MOSaDE (Huang, Qin, Suganthan e Tasgetiren, 2007): adaptacao de
%  estrategia e de CR do SaDE (Qin, Huang e Suganthan, 2009) com selecao
%  por dominancia no estilo GDE3/DEMO. Quatro estrategias (rand/1/bin,
%  rand-to-best/2/bin, rand/2/bin, current-to-rand/1); periodo de
%  aprendizagem LP = 50; F ~ N(0,5; 0,3); CR ~ N(CRm_k; 0,1); x_best
%  sorteado na primeira frente; sucesso = vetor-tentativa sobrevive para a
%  proxima geracao. Mesmo arquivo externo das variantes de DE.
% =====================================================================
function R = RunMOSaDE(dados, params)
    t0 = tic; nVar = dados.nVar; lb = 1; ub = dados.nFornecedores; N = params.nPop; LP = params.LP; nK = 4;
    X = zeros(N, nVar); for i = 1:N, X(i,:) = round(unifrnd(lb, ub, [1 nVar])); end
    [F, P] = evalPop(X, dados);
    [RC, RX, RP] = repUpd(zeros(0,2), zeros(0,nVar), zeros(0,nVar), F(~isdom2(F),:), X(~isdom2(F),:), P(~isdom2(F),:), params.nRep);
    pk = ones(1, nK) / nK; CRm = 0.5 * ones(1, nK);
    NS = zeros(params.MaxIt, nK); NF = zeros(params.MaxIt, nK); CRs = cell(params.MaxIt, nK);
    S = snap_init(); trP = zeros(params.MaxIt, nK); trCR = zeros(params.MaxIt, nK);
    for gen = 1:params.MaxIt
        if gen > LP
            w = gen-LP:gen-1;
            Sk = sum(NS(w,:), 1) ./ max(1, sum(NS(w,:), 1) + sum(NF(w,:), 1)) + 0.01;
            pk = Sk / sum(Sk);
            for k = 1:nK
                v = [CRs{w, k}];
                if ~isempty(v), CRm(k) = median(v); end
            end
        end
        trP(gen,:) = pk; trCR(gen,:) = CRm;
        rk = ndrank2(F); best = find(rk == 1);
        TX = zeros(N, nVar); kk = zeros(N, 1); crv = zeros(N, 1);
        for i = 1:N
            k = find(rand <= cumsum(pk), 1, 'first'); if isempty(k), k = nK; end
            Fi = 0.5 + 0.3 * randn;
            CRi = -1; while CRi < 0 || CRi > 1, CRi = CRm(k) + 0.1 * randn; end
            r = DistinctIdx(N, i, 5); xb = X(best(randi(numel(best))), :);
            switch k
                case 1, v = X(r(1),:) + Fi * (X(r(2),:) - X(r(3),:));
                case 2, v = X(i,:) + Fi * (xb - X(i,:)) + Fi * (X(r(1),:) - X(r(2),:)) + Fi * (X(r(3),:) - X(r(4),:));
                case 3, v = X(r(1),:) + Fi * (X(r(2),:) - X(r(3),:)) + Fi * (X(r(4),:) - X(r(5),:));
                case 4, v = X(i,:) + rand * (X(r(1),:) - X(i,:)) + Fi * (X(r(2),:) - X(r(3),:));
            end
            out = v < lb | v > ub;
            if any(out), v(out) = lb + rand(1, nnz(out)) * (ub - lb); end
            if k == 4
                u = v;
            else
                jr = randi(nVar); mask = rand(1, nVar) <= CRi; mask(jr) = true;
                u = X(i,:); u(mask) = v(mask);
            end
            TX(i,:) = round(u); kk(i) = k; crv(i) = CRi;
        end
        [TF, TP] = evalPop(TX, dados);
        [X, F, P, surv] = gde3_select(X, F, P, TX, TF, TP);
        for k = 1:nK
            NS(gen, k) = sum(surv & kk == k); NF(gen, k) = sum(~surv & kk == k);
            CRs{gen, k} = crv(surv & kk == k)';
        end
        nd = ~isdom2(F);
        [RC, RX, RP] = repUpd(RC, RX, RP, F(nd,:), X(nd,:), P(nd,:), params.nRep);
        S = snap_take(S, gen, RC, dados);
    end
    R = packM(RC, RX, RP, toc(t0), S, struct('pk', trP, 'CRm', trCR));
end

% =====================================================================
%  MO-SHADE canonico: adaptacao do SHADE (Tanabe e Fukunaga, 2013) dentro
%  da selecao GDE3. Memoria H = 100 (entrada sorteada por individuo), F ~
%  Cauchy(M_F, 0,1) truncado em 1, CR ~ N(M_CR, 0,1) cortado em [0, 1],
%  current-to-pbest/1 com p ~ U[2/N, 0,2] sobre (rank, crowding), arquivo
%  de pais substituidos (|A| <= N) para r2, borda por ponto medio, media de
%  Lehmer ponderada para F e media aritmetica ponderada para CR; sucesso =
%  tentativa domina o pai; peso = norma da melhoria normalizada.
% =====================================================================
function R = RunMOSHADE(dados, params)
    t0 = tic; nVar = dados.nVar; lb = 1; ub = dados.nFornecedores; N = params.nPop; H = params.H;
    X = zeros(N, nVar); for i = 1:N, X(i,:) = round(unifrnd(lb, ub, [1 nVar])); end
    [F, P] = evalPop(X, dados);
    [RC, RX, RP] = repUpd(zeros(0,2), zeros(0,nVar), zeros(0,nVar), F(~isdom2(F),:), X(~isdom2(F),:), P(~isdom2(F),:), params.nRep);
    MCR = 0.5 * ones(H, 1); MF = 0.5 * ones(H, 1); kpos = 1; A = zeros(0, nVar);
    S = snap_init(); trS = zeros(params.MaxIt, 1);
    for gen = 1:params.MaxIt
        rk = ndrank2(F); cd = crowd2(F, rk); [~, ordem] = sortrows([rk, -cd]);
        rngObj = max(F, [], 1) - min(F, [], 1); rngObj(rngObj == 0) = 1;
        TX = zeros(N, nVar); Fv = zeros(N, 1); CRv = zeros(N, 1);
        PA = [X; A]; nPA = size(PA, 1);
        for i = 1:N
            ri = randi(H);
            CRi = min(1, max(0, MCR(ri) + 0.1 * randn));
            Fi = 0; while Fi <= 0, Fi = MF(ri) + 0.1 * tan(pi * (rand - 0.5)); end
            Fi = min(Fi, 1);
            p = 2/N + rand * (0.2 - 2/N); np = max(2, round(p * N));
            pb = ordem(randi(np));
            r1 = randi(N); while r1 == i, r1 = randi(N); end
            r2 = randi(nPA); while r2 == i || r2 == r1, r2 = randi(nPA); end
            v = X(i,:) + Fi * (X(pb,:) - X(i,:)) + Fi * (X(r1,:) - PA(r2,:));
            low = v < lb; v(low) = (lb + X(i, low)) / 2;
            high = v > ub; v(high) = (ub + X(i, high)) / 2;
            jr = randi(nVar); mask = rand(1, nVar) <= CRi; mask(jr) = true;
            u = X(i,:); u(mask) = v(mask);
            TX(i,:) = round(u); Fv(i) = Fi; CRv(i) = CRi;
        end
        [TF, TP] = evalPop(TX, dados);
        dom = (TF(:,1) <= F(:,1)) & (TF(:,2) <= F(:,2)) & ((TF(:,1) < F(:,1)) | (TF(:,2) < F(:,2)));
        if any(dom)
            dlt = sqrt(sum(((F(dom,:) - TF(dom,:)) ./ rngObj).^2, 2));
            wgt = dlt / sum(dlt);
            MCR(kpos) = sum(wgt .* CRv(dom));
            MF(kpos) = sum(wgt .* Fv(dom).^2) / max(1e-12, sum(wgt .* Fv(dom)));
            kpos = kpos + 1; if kpos > H, kpos = 1; end
            A = [A; X(dom, :)]; %#ok<AGROW>
            if size(A, 1) > N, A = A(randperm(size(A, 1), N), :); end
        end
        trS(gen) = nnz(dom);
        [X, F, P] = gde3_select(X, F, P, TX, TF, TP);
        nd = ~isdom2(F);
        [RC, RX, RP] = repUpd(RC, RX, RP, F(nd,:), X(nd,:), P(nd,:), params.nRep);
        S = snap_take(S, gen, RC, dados);
    end
    R = packM(RC, RX, RP, toc(t0), S, struct('succ', trS, 'MF', MF, 'MCR', MCR));
end

function [X, F, P, surv] = gde3_select(X, F, P, TX, TF, TP)
% Selecao GDE3/DEMO: a tentativa substitui o pai se o domina; se forem
% mutuamente nao dominados, ambos seguem para a reducao por (rank, crowding).
N = size(X, 1);
dom = (TF(:,1) <= F(:,1)) & (TF(:,2) <= F(:,2)) & ((TF(:,1) < F(:,1)) | (TF(:,2) < F(:,2)));
pdom = (F(:,1) <= TF(:,1)) & (F(:,2) <= TF(:,2)) & ((F(:,1) < TF(:,1)) | (F(:,2) < TF(:,2)));
X(dom,:) = TX(dom,:); F(dom,:) = TF(dom,:); P(dom,:) = TP(dom,:);
ov = find(~dom & ~pdom);
UX = [X; TX(ov,:)]; UF = [F; TF(ov,:)]; UP = [P; TP(ov,:)];
rk = ndrank2(UF); cd = crowd2(UF, rk); [~, o] = sortrows([rk, -cd]); sel = o(1:N);
% sobrevivencia da tentativa i: substituiu o pai e ficou na reducao, ou
% entrou pelo excedente e ficou na reducao
inSel = false(N + numel(ov), 1); inSel(sel) = true;
surv = dom & inSel(1:N);
surv(ov(inSel(N+1:end))) = true;
X = UX(sel,:); F = UF(sel,:); P = UP(sel,:);
end

% =====================================================================
%  Operadores reais (Deb): SBX limitado e mutacao polinomial limitada
% =====================================================================
function [c1, c2] = sbx(p1, p2, pc, eta, lb, ub)
c1 = p1; c2 = p2;
if rand > pc, return; end
for j = 1:numel(p1)
    if rand <= 0.5 && abs(p1(j) - p2(j)) > 1e-14
        y1 = min(p1(j), p2(j)); y2 = max(p1(j), p2(j)); r = rand;
        beta = 1 + 2*(y1 - lb)/(y2 - y1); alpha = 2 - beta^-(eta + 1);
        if r <= 1/alpha, bq = (r*alpha)^(1/(eta + 1)); else, bq = (1/(2 - r*alpha))^(1/(eta + 1)); end
        a1 = 0.5*((y1 + y2) - bq*(y2 - y1));
        beta = 1 + 2*(ub - y2)/(y2 - y1); alpha = 2 - beta^-(eta + 1);
        if r <= 1/alpha, bq = (r*alpha)^(1/(eta + 1)); else, bq = (1/(2 - r*alpha))^(1/(eta + 1)); end
        a2 = 0.5*((y1 + y2) + bq*(y2 - y1));
        a1 = min(max(a1, lb), ub); a2 = min(max(a2, lb), ub);
        if rand <= 0.5, c1(j) = a2; c2(j) = a1; else, c1(j) = a1; c2(j) = a2; end
    end
end
end

function y = polymut(y, pm, eta, lb, ub)
for j = 1:numel(y)
    if rand <= pm
        d1 = (y(j) - lb)/(ub - lb); d2 = (ub - y(j))/(ub - lb); r = rand; mp = 1/(eta + 1);
        if r <= 0.5
            val = 2*r + (1 - 2*r)*(1 - d1)^(eta + 1); dq = val^mp - 1;
        else
            val = 2*(1 - r) + 2*(r - 0.5)*(1 - d2)^(eta + 1); dq = 1 - val^mp;
        end
        y(j) = min(max(y(j) + dq*(ub - lb), lb), ub);
    end
end
end

% =====================================================================
%  Utilitarios em matriz
% =====================================================================
function [F, P] = evalPop(X, dados)
n = size(X, 1); F = zeros(n, 2); P = zeros(n, size(X, 2));
for i = 1:n, [z, p] = CostFunction(X(i,:), dados); F(i,:) = z.'; P(i,:) = p; end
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
    fr = rem & cnt == 0;
    r(fr) = cur; rem(fr) = false;
    cnt = cnt - sum(D(fr, :), 1).';
    cur = cur + 1;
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

function [RC, RX, RP] = repUpd(RC, RX, RP, nC, nX, nP, nRep)
% Mesmo arquivo de UpdateRepositorio, em matriz.
RC = [RC; nC]; RX = [RX; nX]; RP = [RP; nP];
if isempty(RC), return; end
k = ~isdom2(RC); RC = RC(k,:); RX = RX(k,:); RP = RP(k,:);
[~, u] = unique(round(RC, 6), 'rows'); RC = RC(u,:); RX = RX(u,:); RP = RP(u,:);
if size(RC, 1) > nRep
    cd = crowd2(RC, ones(size(RC, 1), 1)); [~, o] = sort(cd, 'descend'); o = o(1:nRep);
    RC = RC(o,:); RX = RX(o,:); RP = RP(o,:);
end
end

function R = pack(rep, tt, S, tr)
if isempty(rep), R = packM(zeros(0,2), zeros(0,13), zeros(0,13), tt, S, tr); return; end
C = horzcat(rep.Cost)';
X = vertcat(rep.Position);
if isfield(rep, 'Feno') && ~isempty(rep(1).Feno), P = vertcat(rep.Feno); else, P = nan(size(X)); end
R = packM(C, X, P, tt, S, tr);
end

function R = packM(C, X, P, tt, S, tr)
R = struct('C', C, 'X', round(X), 'P', P, 'tt', tt, 'snaps', S, 'trace', tr);
end

function C = costs_of(rep)
if isempty(rep) || ~isfield(rep, 'Cost'), C = zeros(0, 2); return; end
C = horzcat(rep.Cost)';
C = C(all(~isnan(C), 2), :);
end

% ---- leitura de variaveis de ambiente ----
function v = getenvnum(name, def)
s = getenv(name); if isempty(s), v = def; else, v = str2double(s); if isnan(v), v = def; end; end
end
function v = getenvvec(name, def)
s = getenv(name); if isempty(s), v = def; else, v = str2num(strrep(s, ',', ' ')); if isempty(v), v = def; end; end %#ok<ST2NM>
end
function v = getenvcell(name, def)
s = getenv(name); if isempty(s), v = def; else, v = strtrim(strsplit(s, ',')); end
end
function v = getenvstr(name, def)
s = getenv(name); if isempty(s), v = def; else, v = s; end
end

% =====================================================================
%  Auxiliares verbatim de Estatistica_REO_V5.m
% =====================================================================
function selftest_domination()
rng(12345, 'twister');
for caso = 1:2
    n = 300; pop = repmat(struct('Cost', [], 'IsDominated', false, 'Rank', []), n, 1);
    for i = 1:n
        if caso == 1, pop(i).Cost = rand(2, 1) * 100;
        else,         pop(i).Cost = round(rand(2, 1) * 6);
        end
    end
    a = DetermineDomination(pop); b = DetermineDomination_ref(pop);
    if ~isequal(logical([a.IsDominated]), logical([b.IsDominated])), error('AUTO-TESTE FALHOU (caso %d): DetermineDomination.', caso); end
    c = NonDominatedSort(pop); d = NonDominatedSort_ref(pop);
    if ~isequal([c.Rank], [d.Rank]), error('AUTO-TESTE FALHOU (caso %d): NonDominatedSort.', caso); end
    C = horzcat(pop.Cost)';
    if ~isequal(ndrank2(C), [c.Rank]'), error('AUTO-TESTE FALHOU (caso %d): ndrank2.', caso); end
    if ~isequal(isdom2(C), logical([a.IsDominated])'), error('AUTO-TESTE FALHOU (caso %d): isdom2.', caso); end
    cc = CalcCrowdingDistance(c);
    if ~isequal(crowd2(C, [c.Rank]'), [cc.CrowdingDistance]'), error('AUTO-TESTE FALHOU (caso %d): crowd2.', caso); end
end
fprintf('Auto-teste (dominancia, ranks, crowding em struct e em matriz): OK.\n');
end

function pop = DetermineDomination(pop)
n = numel(pop);
for i = 1:n, pop(i).IsDominated = false; end
if n < 2, return; end
Costs = horzcat(pop.Cost)';
for i = 1:n
    le = all(Costs <= Costs(i, :), 2);
    lt = any(Costs <  Costs(i, :), 2);
    dom = le & lt; dom(i) = false;
    if any(dom), pop(i).IsDominated = true; end
end
end

function pop = NonDominatedSort(pop)
n = numel(pop);
if n == 0, return; end
Costs = horzcat(pop.Cost)';
D = false(n, n);
for i = 1:n
    le = all(Costs(i, :) <= Costs, 2);
    lt = any(Costs(i, :) <  Costs, 2);
    D(i, :) = (le & lt)';
end
domCount = sum(D, 1)';
rank = zeros(n, 1); remaining = true(n, 1); cur = 1;
while any(remaining)
    front = remaining & (domCount == 0);
    if ~any(front), front = remaining; end
    rank(front) = cur;
    remaining(front) = false;
    domCount = domCount - sum(D(front, :), 1)';
    cur = cur + 1;
end
for i = 1:n, pop(i).Rank = rank(i); end
end

function b = Dominates(a, b_)
    if isstruct(a), a = a.Cost; end; if isstruct(b_), b_ = b_.Cost; end
    b = all(all(a <= b_)) && any(any(a < b_));
end

function pop = DetermineDomination_ref(pop)
    n = numel(pop); for i = 1:n, pop(i).IsDominated = false; end
    for i = 1:n-1
        for j = i+1:n
            if Dominates(pop(i), pop(j)), pop(j).IsDominated = true; end
            if Dominates(pop(j), pop(i)), pop(i).IsDominated = true; end
        end
    end
end

function pop = NonDominatedSort_ref(pop)
    n = numel(pop); domCount = zeros(n,1); dominatedSet = cell(n,1);
    for i = 1:n
        for j = i+1:n, if Dominates(pop(i), pop(j)), dominatedSet{i} = [dominatedSet{i}, j]; domCount(j) = domCount(j) + 1; elseif Dominates(pop(j), pop(i)), dominatedSet{j} = [dominatedSet{j}, i]; domCount(i) = domCount(i) + 1; end; end
    end
    F = find(domCount == 0)'; f_idx = 1;
    while ~isempty(F)
        nextF = []; for i = F, pop(i).Rank = f_idx; for j = dominatedSet{i}, domCount(j) = domCount(j) - 1; if domCount(j) == 0, nextF = [nextF, j]; end; end; end %#ok<AGROW>
        F = nextF; f_idx = f_idx + 1;
    end
end

function pop = CalcCrowdingDistance(pop)
    n = numel(pop); nObj = numel(pop(1).Cost); for i = 1:n, pop(i).CrowdingDistance = 0; end; maxRank = max([pop.Rank]);
    for r = 1:maxRank
        F = find([pop.Rank] == r); l = numel(F); if l == 0, continue; end
        if l <= 2, for i = F, pop(i).CrowdingDistance = inf; end; continue; end
        costs = horzcat(pop(F).Cost)';
        for m = 1:nObj
            [~, idx] = sort(costs(:, m)); F_sorted = F(idx); pop(F_sorted(1)).CrowdingDistance = inf; pop(F_sorted(end)).CrowdingDistance = inf;
            minC = costs(idx(1), m); maxC = costs(idx(end), m); if maxC == minC, continue; end
            for i = 2:l-1, pop(F_sorted(i)).CrowdingDistance = pop(F_sorted(i)).CrowdingDistance + (costs(idx(i+1),m) - costs(idx(i-1),m)) / (maxC - minC); end
        end
    end
end

function popNew = SortAndTruncateNSGA2(pop, nPop)
    ranks = [pop.Rank]; cds = [pop.CrowdingDistance]; [~, order] = sortrows([ranks', -cds']); popNew = pop(order(1:nPop));
end

function idx = TournamentSelection(pop)
    n = numel(pop); i1 = randi(n); i2 = randi(n);
    if pop(i1).Rank < pop(i2).Rank, idx = i1; elseif pop(i2).Rank < pop(i1).Rank, idx = i2; else, if pop(i1).CrowdingDistance > pop(i2).CrowdingDistance, idx = i1; else, idx = i2; end; end
end

function xnew = Mutate(x, pm, VarMin, VarMax)
    j = randi(numel(x)); dx = pm*(VarMax-VarMin); lb = max(VarMin, x(j)-dx); ub = min(VarMax, x(j)+dx); xnew = x; xnew(j) = unifrnd(lb, ub);
end

function idx = RouletteWheelSelection(P)
    r = rand; C = cumsum(P); idx = find(r <= C, 1, 'first');
end

function part = FindGridIndex(part, Grid)
    nObj = numel(part.Cost); nGrid = numel(Grid(1).LB); part.GridSubIndex = zeros(1, nObj);
    for j = 1:nObj, val = part.Cost(j); if isnan(val), idx = nGrid; else, idx = find(val < Grid(j).UB, 1, 'first'); if isempty(idx), idx = numel(Grid(j).UB); end; end; part.GridSubIndex(j) = idx; end
    part.GridIndex = part.GridSubIndex(1); for j = 2:nObj, part.GridIndex = nGrid*(part.GridIndex-1) + part.GridSubIndex(j); end
end

function leader = SelectLeader(rep, repCount, beta)
    GI = [rep(1:repCount).GridIndex]; OC = unique(GI); N = zeros(size(OC)); for k = 1:numel(OC), N(k) = sum(GI == OC(k)); end
    P = exp(-beta*N); P = P./sum(P); sci = RouletteWheelSelection(P); if isempty(sci), sci = randi(numel(OC)); end
    sc = OC(sci); SCM = find(GI == sc); leader = rep(SCM(randi(numel(SCM))));
end

function [rep, repCount] = DeleteOneRepMember(rep, repCount, gamma)
    GI = [rep(1:repCount).GridIndex]; OC = unique(GI); N = zeros(size(OC)); for k = 1:numel(OC), N(k) = sum(GI == OC(k)); end
    P = exp(gamma*(N-max(N))); P = P./sum(P); sci = RouletteWheelSelection(P); if isempty(sci), sci = randi(numel(OC)); end
    sc = OC(sci); SCM = find(GI == sc); remIdx = SCM(randi(numel(SCM)));
    rep(remIdx) = rep(repCount);
    repCount = repCount - 1;
end

function Grid = CreateGrid(pop, repCount, nGrid, alpha)
    if repCount == 0, Grid = repmat(struct('LB', [-inf 0], 'UB', [0 inf]), 2, 1); return; end
    nObj = numel(pop(1).Cost); c = reshape([pop(1:repCount).Cost], nObj, []); c(isnan(c)) = max(c(~isnan(c)));
    cmin = min(c, [], 2); cmax = max(c, [], 2); dc = cmax-cmin; cmin = cmin-alpha*dc; cmax = cmax+alpha*dc;
    empty.LB = []; empty.UB = []; Grid = repmat(empty, nObj, 1);
    for j = 1:nObj, cj = linspace(cmin(j), cmax(j), nGrid+1); Grid(j).LB = [-inf cj]; Grid(j).UB = [cj +inf]; end
end

function w = PreSelecaoMO(filhos, pai)
    Mloc = numel(filhos);
    domPai = false(Mloc, 1);
    for m = 1:Mloc, domPai(m) = Dominates(filhos(m).Cost, pai.Cost); end
    if any(domPai)
        idx = find(domPai);
        sub = DetermineDomination(filhos(idx));
        nd = find(~[sub.IsDominated]);
        pick = idx(nd(randi(numel(nd))));
    else
        sub = DetermineDomination(filhos);
        nd = find(~[sub.IsDominated]);
        pick = nd(randi(numel(nd)));
    end
    w = filhos(pick);
    w.IsDominated = false;
end

function r = DistinctIdx(N, excl, k)
    r = zeros(1, k);
    for a = 1:k
        cand = randi(N);
        while cand == excl || any(cand == r(1:a-1)), cand = randi(N); end
        r(a) = cand;
    end
end

function rep = UpdateRepositorio(rep, novos, nRep)
    rep = [rep; novos];
    if isempty(rep), return; end
    rep = DetermineDomination(rep); rep = rep(~[rep.IsDominated]);
    costs = round(horzcat(rep.Cost)', 6); [~, uIdx] = unique(costs, 'rows'); rep = rep(uIdx);
    if numel(rep) > nRep
        for k = 1:numel(rep), rep(k).Rank = 1; end
        rep = CalcCrowdingDistance(rep);
        [~, ord] = sort([rep.CrowdingDistance], 'descend');
        rep = rep(ord(1:nRep));
    end
end
