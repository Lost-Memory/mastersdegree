function rodar_r1b
% Segunda fila da revisao R1 (depois de rodar_r1). Reexecuta as quatro
% configuracoes publicadas (MO-MC-SHADE, MO-MCDE, NSGA-II, MOEA/D) com as 30
% sementes e K = 13, 5, 2 para (a) conferir bit a bit todas as execucoes
% publicadas e (b) gravar os diagnosticos de reparo/codificacao (diags,
% fenos) que os checkpoints originais nao tem.
cd(fileparts(mfilename('fullpath')));
setenv('R1_WORKERS', num2str(min(11, feature('numcores')))); setenv('R1_SCALE', '');  % pool size only; the results do not depend on it
setenv('R1_GROUP', 'valid'); setenv('R1_OUT', 'out_diag');
setenv('R1_KLIST', '13,5,2'); setenv('R1_SEEDS', ''); setenv('R1_TECHS', '');
falhou = false;
try
    Revisao_R1;
catch ME
    fprintf(2, 'FALHA na fila R1b: %s\n', getReport(ME));
    falhou = true;
end
fprintf('=== FILA R1B CONCLUIDA %s ===\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
if falhou
    error('rodar_r1b:falha', 'Failed group: valid (out_diag)');
end
end
