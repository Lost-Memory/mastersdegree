% Repeticao (K = 13 e 5, maquina ociosa) da medicao de tempo de parede dos onze algoritmos (grupo 'tempo' da revisao R1).
% Rodar com a maquina ociosa. O grupo fixa as sementes 1 a 5, cinco workers (uma execucao por
% worker) e desliga os contadores de diagnostico da avaliacao.
cd(fileparts(mfilename('fullpath')));
setenv('R1_SCALE', ''); setenv('R1_INSTR', '');
setenv('R1_GROUP', 'tempo'); setenv('R1_OUT', 'out_tempo_b');
setenv('R1_KLIST', '13,5'); setenv('R1_SEEDS', ''); setenv('R1_TECHS', '');
falhou = false;
try
    Revisao_R1x;
catch ME
    fprintf(2, 'FALHA no grupo tempo: %s\n', getReport(ME));
    falhou = true;
end
if falhou
    error('rodar_tempo_b:falha', 'Failed group: tempo (out_tempo_b)');
end
