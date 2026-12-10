function rodar_r1
% Fila dos experimentos da revisao R1 (chamada por matlab -batch rodar_r1).
% Cada grupo grava em sua pasta e e retomavel (pula checkpoints existentes).
cd(fileparts(mfilename('fullpath')));
setenv('R1_WORKERS', num2str(min(11, feature('numcores'))));  % pool size only; the results do not depend on it
setenv('R1_SCALE', '');
fila = {
    % grupo, pasta,          K,        sementes, configuracoes
    'fat',   'out_valid_m1', '13',     '1',      'FAT_ctpb_shade_mid_M1,FAT_rand1_dither_clip_M1'
    'comp',  'out_comp',     '13,5,2', '',       'SPEA2,SMSEMOA,MOEADDE,MOSADE,MOSHADE,MOPSO_C'
    'fat',   'out_fat',      '13,5,2', '',       'FAT_rand1_fixed_clip_M1,FAT_rand1_fixed_mid_M1,FAT_rand1_dither_mid_M1,FAT_rand1_shade_clip_M1,FAT_rand1_shade_mid_M1,FAT_ctpb_fixed_clip_M1,FAT_ctpb_fixed_mid_M1,FAT_ctpb_dither_clip_M1,FAT_ctpb_dither_mid_M1,FAT_ctpb_shade_clip_M1'
    'rep',   'out_rep',      '5,2',    '',       ''
    'enc',   'out_enc',      '13,5',   '',       ''
    };
falhas = {};
for k = 1:size(fila, 1)
    setenv('R1_GROUP', fila{k,1}); setenv('R1_OUT', fila{k,2});
    setenv('R1_KLIST', fila{k,3}); setenv('R1_SEEDS', fila{k,4}); setenv('R1_TECHS', fila{k,5});
    try
        Revisao_R1;
    catch ME
        fprintf(2, 'FALHA no grupo %s (%s): %s\n', fila{k,1}, fila{k,2}, getReport(ME));
        falhas{end+1} = sprintf('%s (%s)', fila{k,1}, fila{k,2}); %#ok<AGROW>
    end
end
fprintf('=== FILA R1 CONCLUIDA %s ===\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
if ~isempty(falhas)
    error('rodar_r1:falha', 'Failed groups: %s', strjoin(falhas, ', '));
end
end
