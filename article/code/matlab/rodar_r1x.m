% Fila extra da revisao R1 (chamada por matlab -batch rodar_r1x, depois de rodar_r1 e rodar_r1b).
%  1. grupo 'extra': MC-MOPSO sobre o MOPSO corrigido e versoes de NSGA-II, MOEA/D e MOPSO com os
%     parametros dos artigos originais. 30 sementes, K = 13, 5, 2.
%  2. as duas celulas de referencia do fatorial (MO-MC-SHADE e MO-MCDE com M = 1) com a avaliacao
%     instrumentada, so para os diagnosticos de reparo e codificacao: as frentes sao identicas as
%     das execucoes da ablacao (conferido em K = 13, semente 1), que seguem sendo usadas nas metricas.
%  3. grupo 'congelada' (acrescentado em 08/12/2026): controles do fatorial com a memoria congelada
%     (c = 0) e com F = Cr = 0,5 fixos, para separar o aprendizado da memoria do seu ponto de operacao.
%  4. grupo 'repx' (acrescentado em 08/12/2026): MO-SHADE e MOSaDE com o reparo RW, K = 5 e 2.
cd(fileparts(mfilename('fullpath')));
setenv('R1_WORKERS', num2str(min(11, feature('numcores')))); setenv('R1_SCALE', ''); setenv('R1_INSTR', '');  % pool size only; the results do not depend on it
fila = {
    % grupo, pasta,        K,        sementes, configuracoes
    'extra', 'out_extra',   '13,5,2', '',       ''
    'fat',   'out_fatdiag', '13,5,2', '',       'FAT_ctpb_shade_mid_M1,FAT_rand1_dither_clip_M1'
    'congelada', 'out_congelada', '13,5,2', '', ''
    'repx',  'out_repx',    '5,2',    '',       ''
    };
falhas = {};
for k = 1:size(fila, 1)
    setenv('R1_GROUP', fila{k,1}); setenv('R1_OUT', fila{k,2});
    setenv('R1_KLIST', fila{k,3}); setenv('R1_SEEDS', fila{k,4}); setenv('R1_TECHS', fila{k,5});
    try
        Revisao_R1x;
    catch ME
        fprintf(2, 'FALHA no grupo %s (%s): %s\n', fila{k,1}, fila{k,2}, getReport(ME));
        falhas{end+1} = sprintf('%s (%s)', fila{k,1}, fila{k,2}); %#ok<SAGROW>
    end
end
fprintf('=== FILA R1X CONCLUIDA %s ===\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
if ~isempty(falhas)
    error('rodar_r1x:falha', 'Failed groups: %s', strjoin(falhas, ', '));
end
