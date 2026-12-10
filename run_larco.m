function run_larco(nSeeds,folder)
% LARCO v0 | Reproducible conference benchmark | single MATLAB file
% run_larco(60) : 9540 missions + all figures + verified final ZIP.
% run_larco(3) : 477-mission smoke test (not additional evidence).
% run_larco('figures',folder) : recreate figures from existing results.
% run_larco('figures') : use latest completed results directory.
% No additional MATLAB toolboxes or scripts are required.
if nargin==0, nSeeds=60; end
if nargin<2, folder=[]; end
if ischar(nSeeds)||(isstring(nSeeds)&&isscalar(nSeeds))
    assert(strcmpi(char(nSeeds),'figures'),'Use run_larco(60) or run_larco(''figures'',folder).');
    recoverFigures(folder);
    return;
end
validateattributes(nSeeds,{'numeric'},{'scalar','integer','positive','<=',300});
C.cell=.75; C.radius=.23; C.margin=.045; C.range=3; C.H=6; C.N=100;
C.A=[0 -1;1 0;0 1;-1 0]; C.weight=3; C.recoveryWeight=3; C.scanSD=.035;
C.rw=.065; C.wb=.30; C.dt=.05; C.conf=.99; C.angles=(0:71)'*2*pi/72;
C.goalTol=.25; C.matchAngles=C.angles(1:3:end); C.encScale=1;
methods={'MAP','Robust_Wait','Robust_Active','Recovery_Progress','LARCO'};
families={'Corridors','Shelves','Rooms'}; conditions={'nominal','blackout'};
[Q,mainConditions]=design(C,methods);
root=['LARCO_v0_' datestr(now,'yyyymmdd_HHMMSSFFF')]; mkdir(root);
copyfile([mfilename('fullpath') '.m'],fullfile(root,'run_larco.m'));
assert(norm(integrateDrive([0 0 0],[1 1],1,1,1)-[1 0 0])<1e-10);
assert(abs(ray([0 0 0],[1 0],.25,3,0)-.75)<1e-10);
assert(numel(Q)==53);
assert(abs(exactMcNemar(6,0)-.03125)<1e-12);
assert(exactMcNemar(0,0)==1);
assert(max(abs(holm([.01;.04;.03])-[.03;.06;.06]))<1e-12);
writeDesign(Q,methods,root);
% Reject exact historical and within-run map duplicates (conservative hash).
used=historicalHashes();
vars={'Family','Seed','Condition','Method','TrueMode','Success','Collision','Steps',...
 'Moves','Waits','Recovery','ResolveStep','MeanPlan_ms','Distance_m','PhysicalArrival',...
 'WrongConfidence','Time_s','GoalDeclared','StopReason','MapHash','RngSeed',...
 'Horizon','RecoveryWeight','Margin_m','Confidence','ScanSD_m','EncoderScale',...
 'OutageSteps','Experiment','ScheduleID'};
rows=cell(3*nSeeds*numel(Q),numel(vars)); k=0; examples=cell(3,2);
manifestRows=cell(3*nSeeds,6); mi=0;
for f=1:3
 for s=1:nSeeds
  seed=900000+10000*f+s;
  rng(seed,'twister'); accepted=false;
  for attempt=1:2000
   [M,S,g]=makeMap(f,C); D=distanceField(M,g,C); mh=mapHash(M);
   if all(isfinite(values(D,S))) && ~ismember(mh,used), accepted=true; break; end
  end
  assert(accepted,'Could not generate unique connected map'); used(end+1)=mh;
  [y,x]=find(M); O=C.cell*[x y]; Z=templates(M,O,C);
  truth=mod(s-1,3)+1;
  % Independent deterministic streams, common random numbers across methods.
  rng(seed+40000,'twister'); av=outageSchedules(C.N);
  rng(seed+80000,'twister');
  U.scan=randn(C.N+1,72); U.drive=randn(C.N,4); U.enc=randn(C.N,4);
  U.init=randn(1,3); U.bias=randn(1,2);
  tag=sprintf('%d_%03d',f,s); startRow=k+1;
  writematrix(double(M),fullfile(root,['map_' tag '.csv']));
  writematrix([S;g],fullfile(root,['poses_' tag '.csv']));
  writetable(array2table(double(av),'VariableNames',{'nominal','blackout','short','long'}),...
      fullfile(root,['availability_' tag '.csv']));
  mi=mi+1; manifestRows(mi,:)={f,s,seed,mh,attempt,truth};
  E=cell(2,5);
  for q=1:numel(Q)
   cfg=Q(q); c=cfg.C; v=av(:,cfg.av); m=cfg.method;
   T=mission(M,D,S,g,O,Z,truth,v,U,c,m); k=k+1;
   assert(height(T.log)==T.steps+1 && T.steps<=C.N);
   assert(~(T.success&&T.collision));
   assert(all(abs(sum(T.log{:,{'P1','P2','P3'}},2)-1)<1e-8));
   rows(k,:)={f,s,cfg.name,methods{m},truth,T.success,T.collision,T.steps,...
    T.moves,T.waits,T.recovery,T.resolve,T.ms,T.distance,T.arrived,T.wrong,...
    T.seconds,T.declared,T.stop,mh,seed,c.H,c.recoveryWeight,c.margin,c.conf,...
    c.scanSD,c.encScale,sum(~v),cfg.group,cfg.av};
   writetable(T.log,fullfile(root,sprintf('trace_%s_%s_%s.csv',tag,cfg.name,methods{m})));
   if q<=10, E{ceil(q/5),m}=T; end
  end
  for c=1:2
   e=E(c,:); priority=10*double(e{5}.success && ~e{4}.success)+e{5}.recovery;
   prev=examples{f,c};
   if isempty(prev)||priority>prev.priority
    examples{f,c}=struct('M',M,'S',S,'g',g,'E',{e},'seed',s,'priority',priority);
   end
  end
  % Per-map checkpoint: recover completed maps even if stopped early.
  writetable(cell2table(rows(startRow:k,:),'VariableNames',vars),...
      fullfile(root,['metrics_' tag '.csv']));
  fprintf('%s: %d/%d maps | %d/%d missions\n',families{f},s,nSeeds,k,size(rows,1));
 end
end
assert(k==size(rows,1));
D=cell2table(rows,'VariableNames',vars);
writetable(D,fullfile(root,'metrics.csv'));
writetable(cell2table(manifestRows,'VariableNames',{'Family','Seed','RngSeed','MapHash','Attempts','TrueMode'}),...
 fullfile(root,'map_manifest.csv'));
[ab,base]=alignPairs(D(strcmp(D.Condition,'recovery_weight_0'),:),...
 D(strcmp(D.Condition,'blackout') & strcmp(D.Method,'Recovery_Progress'),:));
assert(isequaln(ab{:,{'Success','Collision','Steps','Moves','Waits','Recovery','Distance_m','Time_s'}},...
 base{:,{'Success','Collision','Steps','Moves','Waits','Recovery','Distance_m','Time_s'}}),...
 'Zero recovery-information ablation differs from Recovery Progress');
Summary=summarize(D,false); FamilySummary=summarize(D,true);
writetable(Summary,fullfile(root,'summary.csv'));
writetable(FamilySummary,fullfile(root,'summary_by_family.csv'));
Paired=pairedTests(D,mainConditions,methods);
writetable(Paired,fullfile(root,'paired_tests.csv'));
Sensitivity=sensitivityPairs(D,Q);
writetable(Sensitivity,fullfile(root,'sensitivity_pairs.csv'));
disp(Summary(strcmp(Summary.Experiment,'main'),:)); disp(Paired(Paired.Primary,:));
save(fullfile(root,'experiment.mat'),'D','Summary','FamilySummary','Paired','Sensitivity','C','Q','examples','methods','families','conditions','mainConditions');
required=validateNumerical(root,D);
archiveResults(root,[root '_numeric.zip'],required);
fprintf('NUMERIC BACKUP READY: %s_numeric.zip\n',root);
finishFigures(root,[root '_complete.zip'],C,Summary,examples,methods,families,conditions,mainConditions,required);
end


function recoverFigures(folder)
% Reuse only actual saved MATLAB data, without rerunning missions.
if isempty(folder)
    d=dir('LARCO_v0*'); d=d([d.isdir]);
    keep=arrayfun(@(q)isfile(fullfile(q.name,'experiment.mat'))&& ...
        isfile(fullfile(q.name,'metrics.csv')),d);
    d=d(keep); assert(~isempty(d),'No completed simulation directory found. Extract the numerical ZIP first.');
    [~,i]=max([d.datenum]); folder=d(i).name;
end
folder=char(folder); assert(isfolder(folder),'Results directory does not exist: %s',folder);
% Preserve original simulation source, if it differs from this public file.
current=[mfilename('fullpath') '.m']; target=fullfile(folder,'run_larco.m');
assert(isfile(target),'Original simulation source missing.');
if ~strcmp(fileread(current),fileread(target))
    original=fullfile(folder,'simulation_source_original.txt');
    if ~isfile(original), copyfile(target,original); end
    copyfile(current,target,'f');
end
A=load(fullfile(folder,'experiment.mat'),'D','C','Summary','examples','methods','families','conditions','mainConditions');
required=validateNumerical(folder,A.D);
if isfile(fullfile(folder,'simulation_source_original.txt'))
    required{end+1}='simulation_source_original.txt';
end
[parent,~,~]=fileparts(folder); if isempty(parent), parent=pwd; end
archive=fullfile(parent,['LARCO_v0_reproduced_' datestr(now,'yyyymmdd_HHMMSSFFF') '_complete.zip']);
fprintf('RENDER ONLY: %d saved missions; no simulations repeated.\n',height(A.D));
finishFigures(folder,archive,A.C,A.Summary,A.examples,A.methods,A.families,A.conditions,A.mainConditions,required);
end


function required=validateNumerical(root,D)
% Check all expected numerical file names before making either archive.
required={'run_larco.m','experiment.mat','metrics.csv','summary.csv', ...
    'summary_by_family.csv','paired_tests.csv','sensitivity_pairs.csv','design.csv','map_manifest.csv'};
M=readtable(fullfile(root,'map_manifest.csv'));
assert(height(D)==53*height(M),'Incomplete 53-configuration benchmark.');
assert(height(unique(D(:,{'Family','Seed','Condition','Method'})))==height(D),'Duplicate mission keys.');
for i=1:height(M)
    tag=sprintf('%d_%03d',M.Family(i),M.Seed(i));
    required=[required {['map_' tag '.csv'],['poses_' tag '.csv'], ...
        ['availability_' tag '.csv'],['metrics_' tag '.csv']}]; %#ok<AGROW>
end
for i=1:height(D)
    tag=sprintf('%d_%03d',D.Family(i),D.Seed(i));
    required{end+1}=sprintf('trace_%s_%s_%s.csv',tag,D.Condition{i},D.Method{i}); %#ok<AGROW>
end
q=dir(root); q=q(~[q.isdir] & [q.bytes]>0);
assert(all(ismember(required,{q.name})),'Some numerical files are missing or empty.');
fprintf('NUMERICAL FILE CHECK: %d missions, %d maps.\n',height(D),height(M));
end


function finishFigures(root,archive,C,Summary,examples,methods,families,conditions,mainConditions,required)
% The final archive is never created before all graphical checks pass.
% Each operation is independent; failure of one does not skip the others.
out=fullfile(root,'figures'); if ~isfolder(out), mkdir(out); end
fid=fopen(fullfile(root,'generation_log.txt'),'w'); assert(fid>0,'Cannot create graphics log.');
logGuard=onCleanup(@() fclose(fid));
failed=0; expected={}; manifest=cell(6,4);
for f=1:3
    for c=1:2
        B=examples{f,c}; name=[families{f} '_' conditions{c}]; L=B.E{5}.log;
        t=snapshot(B);
        manifest(2*(f-1)+c,:)={families{f},conditions{c},B.seed,L.Step(t)};
        a=[name '_3d.png']; b=[name '_entropy.svg']; expected=[expected {a,b}]; %#ok<AGROW>
        failed=failed+graphicJob(out,a,@(p) drawScene(B,C,t,p),fid);
        failed=failed+graphicJob(out,b,@(p) chartSVG(B,methods,p),fid);
    end
end
[~,f]=max(cellfun(@(b)b.priority,examples(:,2))); B=examples{f,2}; L=B.E{5}.log; t=snapshot(B);
extra={'benchmark.svg','robot_model.png','robot_in_environment.png','navigation.gif', ...
    'stress_success.svg','sensitivity_success.svg','recovery_paths.svg','robustness_success.svg'};
jobs={@(p)benchmarkSVG(Summary,methods,p),@(p)drawRobot(C,p), ...
    @(p)drawCloseup(B,C,t,p),@(p)animationGIF(B,C,p), ...
    @(p)stressSVG(Summary,mainConditions,p),@(p)sensitivitySVG(Summary,p), ...
    @(p)recoveryPathsSVG(B,C,p),@(p)robustnessSVG(Summary,mainConditions,p)};
for j=1:numel(extra)
    failed=failed+graphicJob(out,extra{j},jobs{j},fid);
end
expected=[expected extra];
writetable(cell2table(manifest,'VariableNames',{'Family','Condition','Seed','SnapshotStep'}), ...
    fullfile(out,'render_manifest.csv'));
% Record the precise map and snapshot used by the additional case figures.
casefiles={'robot_in_environment.png';'navigation.gif';'recovery_paths.svg'};
writetable(table(casefiles,repmat(families(f),3,1),repmat({'blackout'},3,1), ...
    repmat(B.seed,3,1),[L.Step(t);NaN;NaN], ...
    'VariableNames',{'Artifact','Family','Condition','Seed','SnapshotStep'}), ...
    fullfile(out,'case_manifest.csv'));
% Validate again after *all* figures, including stress and sensitivity.
for j=1:numel(expected)
    try, validateGraphic(fullfile(out,expected{j}));
    catch ME, failed=failed+1; fprintf(fid,'FINAL CHECK FAILED %s: %s\n',expected{j},ME.message); end
end
fprintf(fid,'Graphics expected: %d\nFailures: %d\n',numel(expected),failed);
clear logGuard; % flush and close before compression
if failed>0
    error('LARCO:GraphicsIncomplete','Graphics incomplete (%d failures). Numerical data preserved. See %s; rerun run_larco(''figures'',folder).',failed,fullfile(root,'generation_log.txt'));
end
expected=[expected {'render_manifest.csv','case_manifest.csv'}];
for j=1:numel(expected), required{end+1}=fullfile('figures',expected{j}); end
required{end+1}='generation_log.txt';
fprintf('GRAPHICS READY: 20 validated figures/animation. Packing final ZIP.\n');
archiveResults(root,archive,required);
fprintf('DONE: %s | graphics failures: 0\n',archive);
% Interactive view is optional in practice; it cannot compromise the archive.
try
    [V,F,RGB]=scene(B,C,t); figure('Color','w','Name','LARCO 3D');
    patch('Vertices',V,'Faces',F,'FaceVertexCData',RGB,'FaceColor','flat','EdgeColor','none');
    axis equal; axis tight; view(38,60); grid on; xlabel('x (m)'); ylabel('y (m)'); zlabel('z (m)');
    title(sprintf('LARCO | %s | blackout | step %d',families{f},L.Step(t))); rotate3d on; drawnow;
catch ME, warning('Display failed; verified ZIP saved: %s',ME.message); end
end


function t=snapshot(B)
L=B.E{5}.log; t=find(L.RecoveryAction>0,1); if isempty(t), t=min(4,height(L)); end
end

function drawScene(B,C,t,p)
[V,F,R]=scene(B,C,t); rasterScene(V,F,R,p);
end

function drawRobot(C,p)
[V,F,R]=robotMesh([],[],[],[0 0],0,C.radius); rasterScene(V,F,R,p);
end

function drawCloseup(B,C,t,p)
L=B.E{5}.log; [V,F,R]=scene(B,C,t); focus=C.cell*[L.TrueX(t) L.TrueY(t) 0];
rasterScene(V,F,R,p,1200,900,focus,3);
end

function fail=graphicJob(out,name,job,fid)
file=fullfile(out,name); fail=0; fprintf('Rendering %s ...\n',name);
try
    % Do not accidentally validate a stale artifact from a previous attempt.
    removeFile(file); job(file); validateGraphic(file);
    fprintf(fid,'OK %s\n',name); fprintf('OK %s\n',name);
catch ME
    fail=1; fprintf(fid,'FAIL %s: %s\n',name,ME.message);
    fprintf(2,'FAIL %s: %s\n',name,ME.message);
end
end

function validateGraphic(file)
q=dir(file); assert(numel(q)==1 && q.bytes>0,'Missing or empty file: %s',file);
[~,~,ext]=fileparts(file);
switch lower(ext)
    case '.png'
        I=imread(file); assert(size(I,1)>0 && size(I,2)>0 && min(I(:))<max(I(:)),'Invalid or blank PNG.');
    case '.gif'
        a=imfinfo(file); assert(numel(a)>=2,'GIF has fewer than two frames.');
        for k=1:numel(a), I=imread(file,k); assert(~isempty(I),'Invalid GIF frame.'); end
    case '.svg'
        t=strtrim(fileread(file)); assert(startsWith(t,'<svg ')&&endsWith(t,'</svg>'),'Incomplete SVG document.');
end
end


function [Q,names]=design(C,methods)
names={'nominal','blackout','blackout_short','blackout_long','lidar_x2','lidar_x3','encoder_x2','encoder_x3'};
Q=struct('name',{},'group',{},'method',{},'av',{},'C',{});
for j=1:8
 c=C; av=2;
 if j==1, av=1; elseif j==3, av=3; elseif j==4, av=4; end
 if j==5, c.scanSD=2*C.scanSD; elseif j==6, c.scanSD=3*C.scanSD; end
 if j==7, c.encScale=2; elseif j==8, c.encScale=3; end
 for m=1:numel(methods), Q(end+1)=spec(names{j},'main',m,av,c); end
end
for h=[2 4 8 10], c=C; c.H=h; Q(end+1)=spec(sprintf('horizon_%d',h),'sensitivity',5,2,c); end
for w=[0 1 5 10], c=C; c.recoveryWeight=w; Q(end+1)=spec(sprintf('recovery_weight_%d',w),'sensitivity',5,2,c); end
for mm=[20 60 100], c=C; c.margin=mm/1000; Q(end+1)=spec(sprintf('margin_%dmm',mm),'sensitivity',5,2,c); end
for cf=[950 999], c=C; c.conf=cf/1000; Q(end+1)=spec(sprintf('confidence_%d',cf),'sensitivity',5,2,c); end
end

function writeDesign(Q,methods,root)
R=cell(numel(Q),10);
for j=1:numel(Q)
 q=Q(j); c=q.C;
 R(j,:)={q.name,q.group,methods{q.method},q.av,c.H,c.recoveryWeight,...
  c.margin,c.conf,c.scanSD,c.encScale};
end
writetable(cell2table(R,'VariableNames',{'Condition','Experiment','Method','ScheduleID',...
 'Horizon','RecoveryWeight','Margin_m','Confidence','ScanSD_m','EncoderScale'}),...
 fullfile(root,'design.csv'));
end

function q=spec(name,group,method,av,C)
q=struct('name',name,'group',group,'method',method,'av',av,'C',C);
end

function av=outageSchedules(N)
% Columns: nominal, reference, short, long. Shared later onset times.
av=true(N+1,4); a=[1 randi([10 44])+1 randi([10 44])+1];
for j=1:3
 if j==1, d=randi([4 9]); else, d=randi([3 9]); end
 lengths=[d randi([2 5]) randi([15 30])];
 for k=1:3, av(a(j):min(N+1,a(j)+lengths(k)-1),k+1)=false; end
end
end

function h=mapHash(M)
h=0; for v=double(M(:))', h=mod(131*h+v+1,1000000007); end
end

function h=historicalHashes()
% Frozen exclusion fingerprints: 180 development maps, not evaluation inputs.
h=[307654073 814484034 762827458 309627682 333815297 760327539 309148611 208138388 ...
171892554 437011241 261213528 82497643 99027578 341140170 886839794 173666591 ...
118013168 740752451 602181343 317860763 434045167 42722574 860718780 198164108 ...
785131778 441911465 427997897 174476565 987353569 824197234 483631641 758973221 ...
470925706 198344317 791510980 485860525 398272632 700600109 163441770 879820967 ...
472610744 224502430 14317979 559399765 971664843 664850489 48124692 452134480 ...
959663375 371015119 256846482 631500849 872855744 120081588 120240114 856723442 ...
10114460 33267842 372857184 480193570 93452434 251091102 706036202 856867422 ...
961511818 935383398 737170074 811336303 325368782 738671154 249342199 550040819 ...
355006447 912807373 805471768 954511487 86804081 218986682 267685991 654386987 ...
58232404 463994073 502223111 270556714 420392475 874032722 981817818 549332320 ...
241686854 674956217 811523590 816309085 409018552 223558517 859709822 580252008 ...
180272971 787012082 908978529 168149863 956721434 445714607 140637110 963007654 ...
455134368 887044227 861982364 510729417 845352274 643165493 30308756 914125675 ...
537679106 654060697 96127003 644777454 941121947 662789369 615204674 177897781 ...
874643684 334138566 764279933 122840982 557423688 972295773 769355223 862006170 ...
752219486 654275705 721231253 548018217 499067697 103325107 871535831 658156287 ...
54962209 373973145 782167840 770231010 189038872 937247981 391962258 189084562 ...
441527872 219028758 820126615 839332758 210936998 899536023 914212215 139058747 ...
300430391 629010453 66258743 443675092 289696554 80171594 452655272 795322450 ...
572283260 438566956 638371759 864543236 758514195 996312679 685263104 771381824 ...
98858399 422081460 478395474 87797833 637120849 597434150 528502917 912735549 ...
743000046 738322312 437220980 467141859];
end

function S=summarize(D,byFamily)
R={}; names=unique(D.Condition,'stable'); methods=unique(D.Method,'stable');
if byFamily, fam=1:3; else, fam=0; end
for f=fam
 for j=1:numel(names)
  for m=1:numel(methods)
   mask=strcmp(D.Condition,names{j}) & strcmp(D.Method,methods{m});
   if f>0, mask=mask & D.Family==f; end
   d=D(mask,:); n=height(d); if n==0, continue; end
   [lo,hi]=wilson(sum(d.Success),n); [cl,ch]=wilson(sum(d.Collision),n);
   R(end+1,:)={f,names{j},methods{m},d.Experiment{1},n,mean(d.Success),lo,hi,...
    mean(d.Collision),cl,ch,mean(d.PhysicalArrival),mean(d.Steps),mean(d.Waits),...
    mean(d.Distance_m),mean(d.Time_s),mean(d.WrongConfidence),mean(d.MeanPlan_ms,'omitnan'),...
    mean(d.Recovery),mean(d.GoalDeclared & ~d.PhysicalArrival),mean(d.OutageSteps)};
  end
 end
end
S=cell2table(R,'VariableNames',{'Family','Condition','Method','Experiment','N','SuccessRate',...
 'SuccessCI_L','SuccessCI_U','CollisionRate','CollisionCI_L','CollisionCI_U','ArrivalRate',...
 'MeanSteps','MeanWaits','MeanDistance_m','MeanTime_s','WrongConfidenceRate','MeanPlan_ms',...
 'MeanRecovery','FalseGoalRate','MeanScheduledOutageSteps'});
end

function [lo,hi]=wilson(k,n)
z=1.95996398454005; p=k/n; a=1+z^2/n;
c=(p+z^2/(2*n))/a; d=z*sqrt(p*(1-p)/n+z^2/(4*n^2))/a;
lo=max(0,c-d); hi=min(1,c+d);
end

function P=pairedTests(D,names,methods)
R={};
for j=1:numel(names)
 a=D(strcmp(D.Condition,names{j}) & strcmp(D.Method,'LARCO'),:);
 for m=1:4
  b=D(strcmp(D.Condition,names{j}) & strcmp(D.Method,methods{m}),:);
  [a,b]=alignPairs(a,b);
  primary=strcmp(names{j},'blackout') && m==4;
  R(end+1,:)=pairRow(a,b,names{j},methods{m},primary);
 end
end
P=cell2table(R,'VariableNames',pairNames());
% Primary test: success, reference blackout versus Recovery Progress, alpha=.05.
% All other success tests form a secondary Holm family; collision tests separate.
P.SuccessP_Holm=nan(height(P),1); ix=~P.Primary;
P.SuccessP_Holm(ix)=holm(P.SuccessP(ix)); P.CollisionP_Holm=holm(P.CollisionP);
end

function P=sensitivityPairs(D,Q)
a=D(strcmp(D.Condition,'blackout') & strcmp(D.Method,'LARCO'),:); R={};
for j=41:numel(Q)
 b=D(strcmp(D.Condition,Q(j).name) & strcmp(D.Method,'LARCO'),:);
 [b,a]=alignPairs(b,a);
 R(end+1,:)=pairRow(b,a,Q(j).name,'LARCO_reference',false);
end
P=cell2table(R,'VariableNames',pairNames());
P.SuccessP_Holm=holm(P.SuccessP); P.CollisionP_Holm=holm(P.CollisionP);
end

function [a,b]=alignPairs(a,b)
a=sortrows(a,{'Family','Seed'}); b=sortrows(b,{'Family','Seed'});
assert(height(a)==height(b) && all(a.MapHash==b.MapHash) && all(a.TrueMode==b.TrueMode));
end

function r=pairRow(a,b,name,reference,primary)
win=sum(a.Success & ~b.Success); loss=sum(~a.Success & b.Success);
cwin=sum(~a.Collision & b.Collision); closs=sum(a.Collision & ~b.Collision);
n=height(a); delta=double(a.Success)-double(b.Success);
% Conservative exact 95% paired-difference interval using Bonferroni
% bounds on the two discordance proportions.
[wl,wu]=cpBounds(win,n,.025); [ll,lu]=cpBounds(loss,n,.025);
effect=mean(delta); d=double(a.Steps)-double(b.Steps);
w=double(a.Waits)-double(b.Waits);
r={name,reference,primary,n,win,loss,effect,max(-1,wl-lu),min(1,wu-ll),...
 exactMcNemar(win,loss),cwin,closs,mean(double(a.Collision)-double(b.Collision)),...
 exactMcNemar(cwin,closs),mean(d),mean(w),mean(a.Time_s-b.Time_s),...
 mean(a.Distance_m-b.Distance_m)};
end

function v=pairNames()
v={'Condition','Reference','Primary','N','SuccessWins','SuccessLosses','SuccessDelta',...
 'PairedExactCI_L','PairedExactCI_U','SuccessP','CollisionWins','CollisionLosses',...
 'CollisionDelta','CollisionP','MeanStepsDelta','MeanWaitsDelta','MeanTimeDelta_s','MeanDistanceDelta_m'};
end

function [lo,hi]=cpBounds(k,n,alpha)
lo=0; hi=1;
if k>0, lo=betaincinv(alpha/2,k,n-k+1); end
if k<n, hi=betaincinv(1-alpha/2,k+1,n-k); end
end

function p=exactMcNemar(b,c)
n=b+c; k=min(b,c);
if n==0, p=1; else, p=min(1,2*betainc(.5,n-k,k+1)); end
end

function p=holm(p)
[v,ix]=sort(p(:)); n=numel(v); w=min(1,cummax(v.*(n:-1:1)')); p(ix)=w;
end

function stressSVG(S,names,file)
f=fopen(file,'w'); assert(f>0); guard=onCleanup(@() fclose(f)); %#ok<NASGU>
fprintf(f,'<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="520" viewBox="0 0 1040 520" font-family="Arial,sans-serif" font-size="14"><rect width="1040" height="520" fill="white"/><text x="20" y="35" font-size="21">Success under sensor and odometry stress</text>');
for j=1:numel(names)
 y=65+48*(j-1); a=S(strcmp(S.Condition,names{j}) & strcmp(S.Method,'LARCO'),:);
 b=S(strcmp(S.Condition,names{j}) & strcmp(S.Method,'Recovery_Progress'),:);
 fprintf(f,'<text x="15" y="%d">%s</text>',y+13,strrep(names{j},'_',' '));
 svgBars(f,y,100*a.SuccessRate,100*b.SuccessRate);
end
fprintf(f,'<text x="220" y="495" fill="#1658d6">LARCO</text><text x="420" y="495" fill="#008b8b">Recovery Progress</text></svg>');
end

function sensitivitySVG(S,file)
f=fopen(file,'w'); assert(f>0); guard=onCleanup(@() fclose(f)); %#ok<NASGU>
fprintf(f,'<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="800" font-family="Arial,sans-serif" font-size="14"><rect width="1040" height="800" fill="white"/><text x="20" y="35" font-size="21">One-factor sensitivity: LARCO success</text>');
a=S(strcmp(S.Method,'LARCO') & (strcmp(S.Experiment,'sensitivity')|strcmp(S.Condition,'blackout')),:);
for j=1:height(a)
 y=65+48*(j-1); p=100*a.SuccessRate(j);
 fprintf(f,'<text x="15" y="%d">%s</text><rect x="220" y="%d" width="%.2f" height="20" fill="#1658d6"/><text x="%.2f" y="%d">%.1f%%</text>',y+15,strrep(a.Condition{j},'_',' '),y,6*p,230+6*p,y+15,p);
end
fprintf(f,'</svg>');
end

function svgBars(f,y,a,b)
fprintf(f,'<rect x="220" y="%d" width="%.2f" height="15" fill="#1658d6"/><text x="%.2f" y="%d">%.1f%%</text>',y,6*a,230+6*a,y+12,a);
fprintf(f,'<rect x="220" y="%d" width="%.2f" height="15" fill="#008b8b"/><text x="%.2f" y="%d">%.1f%%</text>',y+18,6*b,230+6*b,y+30,b);
end

function [M,S,g]=makeMap(f,C)
M=false(19,29); M([1 end],:)=true; M(:,[1 end])=true; M(5:16,[10 20])=true;
S=[5 11;15 11;25 11]; g=[15 3];
for j=1:3
 x=S(j,1); y=S(j,2);
 switch f
  case 1, M(7:14,[x-2 x+2])=true; M(7,x-2:x+2)=false;
  case 2, M([8 14],x-3:x+3)=true; M(8,x-3)=false; M(14,x+3)=false;
  case 3, M([7 15],x-4:x+4)=true; M(7,x-3)=false; M(15,x+3)=false; M(9:13,x-3)=true;
 end
 for k=1:12
  xx=x+randi([-4 4]); yy=randi([5 17]);
  if (abs(xx-x)<=3 && abs(yy-y)<=3)||xx<=1||xx>=29||ismember(xx,[10 20]), continue; end
  M(yy,xx)=rand<.65;
 end
end
% Identical local geometry within nominal 360-degree sensor range.
% Copy 7x7 patch (first visible external cell begins 3.5 cells away).
Q=M(8:14,2:8); Q(4,4)=false;
for j=1:3, M(8:14,S(j,1)+(-3:3))=Q; end
end

function Z=templates(M,O,C)
Z=zeros([size(M) numel(C.matchAngles)]);
[y,x]=find(~M);
for j=1:numel(x)
 Z(y(j),x(j),:)=reshape(ray([C.cell*[x(j) y(j)] 0],O,C.cell/2,C.cell*C.range,C.matchAngles),1,1,[]);
end
end

function T=mission(M,D,S,g,O,Z,truth,av,U,C,m)
% True pose is used only by sensor/plant/evaluation. Planner sees P,w only.
P=[C.cell*S zeros(3,1)]; x=P(truth,:)+U.init.*[.012 .012 .008]; w=ones(3,1)/3;
T.success=false; T.collision=false; T.moves=0; T.waits=0; T.recovery=0;
T.resolve=NaN; T.distance=0; T.seconds=0; T.wrong=false; times=[]; pending=[];
a=0; rec=0; old=[]; L=zeros(C.N+1,26+72); n=0;
for t=0:C.N
 scan=nan(1,72);
 if av(t+1) && ~T.collision
  scan=max(0,min(C.cell*C.range,ray(x,O,C.cell/2,C.cell*C.range,C.angles)+C.scanSD*U.scan(t+1,:)));
  [P,w]=update(P,w,scan(1:3:end),O,C);
 end
 [~,j]=max(w); [v,ord]=sort(w,'descend'); k=find(cumsum(v)>=C.conf,1); keep=sort(ord(1:k));
 if m==1, keep=j; end
 if ~isequal(keep,old), pending=[]; end; old=keep;
 if w(truth)>=C.conf && isnan(T.resolve), T.resolve=t; end
 T.wrong=T.wrong||any(w((1:3)~=truth)>=C.conf);
 H=-sum(w.*log2(max(w,realmin))); n=n+1;
 L(n,:)=[t x(1:2)/C.cell w' H av(t+1) a rec T.moves T.collision x(3) ...
  P(:,1)' P(:,2)' P(:,3)' T.distance T.seconds norm(P(j,1:2)-x(1:2)) max(w) scan];
 near=vecnorm(P(:,1:2)-C.cell*g,2,2)<=C.goalTol;
 declared=(m==1 && near(j))||(m>=2 && sum(w(near))>=C.conf);
 if T.collision||declared||t==C.N, break; end
 rec=0; tic;
 % Recheck any committed recovery action against current continuous belief.
 if ~isempty(pending) && ~safeAction(P(keep,:),P(j,:),pending(1),O,C), pending=[]; end
 if isempty(pending)
  pending=plan(M,D,Z,P,keep,j,O,C,1,C.weight*double(m>=3),av(t+1));
  if isempty(pending)&&m>=4
   pending=plan(M,D,Z,P,keep,j,O,C,C.H,C.recoveryWeight*double(m==5),av(t+1));
   if ~isempty(pending), T.recovery=T.recovery+1; rec=1; end
  end
 else, rec=1; end
 times(end+1)=toc*1000;
 if isempty(pending), a=0; T.waits=T.waits+1; T.seconds=T.seconds+1; continue; end
 a=pending(1); pending(1)=[];
 target=C.cell*(round(P(j,1:2)/C.cell)+C.A(a,:));
 delta=target-P(j,1:2); yaw=atan2(delta(2),delta(1));
 [x,P,hit,dist,secs]=act(x,P,j,yaw,norm(delta),O,C,U,t+1);
 T.distance=T.distance+dist; T.seconds=T.seconds+secs;
 T.collision=hit; if ~hit, T.moves=T.moves+1; end
end
T.steps=L(n,1); T.arrived=norm(x(1:2)-C.cell*g)<=C.goalTol;
T.success=declared && T.arrived && ~T.collision; T.declared=declared;
if T.collision, T.stop='collision'; elseif T.success, T.stop='confirmed_goal';
elseif declared, T.stop='false_goal_declaration'; else, T.stop='step_limit'; end
T.ms=mean(times); T.log=array2table(L(1:n,:), 'VariableNames',...
 [{'Step','TrueX','TrueY','P1','P2','P3','Entropy_bits','LidarAvailable','Action','RecoveryAction','Moves','Collision','TrueYaw',...
 'H1X_m','H2X_m','H3X_m','H1Y_m','H2Y_m','H3Y_m','H1Yaw','H2Yaw','H3Yaw','Distance_m','Time_s','MAPError_m','MaxProbability'},...
 arrayfun(@(q)sprintf('Range_%02d_m',q),1:72,'UniformOutput',false)]);
end

function [P,w]=update(P,w,z,O,C)
% Local scan matching per mode, tempered likelihood; soft weights never zero.
E=[0 0 0;.035 0 0;-.035 0 0;0 .035 0;0 -.035 0;0 0 .025;0 0 -.025];
ll=zeros(3,1);
for j=1:3
 best=inf; q=P(j,:);
 for k=1:size(E,1)
  p=P(j,:)+E(k,:); if clearance(p(1:2),O,C)<C.radius, continue; end
  r=ray(p,O,C.cell/2,C.cell*C.range,C.matchAngles)-z;
  cost=mean(min((r/.09).^2,25))+.07*double(k>1);
  if cost<best, best=cost; q=p; end
 end
 P(j,:)=q; ll(j)=-4*min(best,25);
end
w=log(max(w,1e-5))+ll; w=exp(w-max(w)); w=max(w/sum(w),1e-5); w=w/sum(w);
end

function path=plan(M,D,Z,P,keep,j,O,C,H,weight,available)
Q=round(P(keep,1:2)/C.cell); path=[]; best=0;
if ~all(isFree(M,Q)), return; end
base=mean(values(D,Q)); if ~isfinite(base), return; end
cap=(2*H+1)^2; nodes=zeros(cap,2); paths=cell(cap,1); seen=false(2*H+1); seen(H+1,H+1)=true;
head=1; tail=1;
while head<=tail
 d=nodes(head,:); prev=paths{head}; head=head+1;
 if numel(prev)>=H, continue; end
 for a=1:4
  u=d+C.A(a,:); ix=u+H+1; if seen(ix(2),ix(1)), continue; end
  Y=Q+u; if ~all(isFree(M,Y)), continue; end
  if isempty(prev)&&~safeAction(P(keep,:),P(j,:),a,O,C), continue; end
  % Future prefixes are checked on grid; first edge checked continuously.
  seen(ix(2),ix(1))=true; next=[prev a]; tail=tail+1; nodes(tail,:)=u; paths{tail}=next;
  cost=mean(values(D,Y)); if ~isfinite(cost), continue; end
  score=base-cost-.2*numel(next);
  if weight>0 && available
   score=score+weight*infoScore(Z,Y);
  end
  if score>best+1e-9, best=score; path=next; end
 end
end
end

function I=infoScore(Z,Y)
% Pairwise scan distinguishability proxy (not exact mutual information).
K=size(Y,1); I=0;
for i=1:K
 for j=i+1:K
  e=Z(Y(i,2),Y(i,1),:)-Z(Y(j,2),Y(j,1),:);
  I=I+2/K^2*(1-exp(-mean(e(:).^2)/(.15^2)));
 end
end
I=I*log2(max(K,1))*1.5;
end

function yes=safeAction(P,ref,a,O,C)
delta=C.cell*(round(ref(1:2)/C.cell)+C.A(a,:))-ref(1:2);
n=max(1,ceil(norm(delta)/.04)); yes=true;
for j=1:size(P,1)
 th=P(j,3)-ref(3); v=delta*[cos(th) sin(th);-sin(th) cos(th)];
 X=P(j,1:2)+((0:n)'/n).*v;
 if any(clearance(X,O,C)<=C.radius+C.margin+norm(delta)/(2*n)), yes=false; return; end
end
end

function d=clearance(P,O,C)
dx=max(abs(P(:,1)-O(:,1)')-C.cell/2,0); dy=max(abs(P(:,2)-O(:,2)')-C.cell/2,0);
d=sqrt(min(dx.^2+dy.^2,[],2));
end

function [x,P,hit,dist,secs]=act(x,P,j,yaw,len,O,C,U,t)
% Rotate then translate: wheel slip and noisy wheel encoders. All modes use same encoders.
turn=wrap(yaw-P(j,3)); hit=false; dist=0; secs=0;
for phase=1:2
 if phase==1, dur=abs(turn)/1.2; v=0; om=1.2*sign(turn);
 else, dur=len/.30; v=.30; om=0; end
 if dur<1e-9, continue; end
 n=max(1,ceil(dur/C.dt)); h=dur/n; cmd=[v-om*C.wb/2 v+om*C.wb/2]/C.rw;
 ix=2*phase-1:2*phase;
 real=cmd.*(1+.004*U.drive(t,ix)); enc=real.*(1+.001*C.encScale*U.bias)+.006*C.encScale*U.enc(t,ix);
 for k=1:n
  q=integrateDrive(x,real,C.rw,C.wb,h); d=norm(q(1:2)-x(1:2));
  % Conservative swept-circle sampling for physical contact.
  if clearance(q(1:2),O,C)<=C.radius+d/2, hit=true; return; end
  x=q; dist=dist+d; secs=secs+h;
  for i=1:3, P(i,:)=integrateDrive(P(i,:),enc,C.rw,C.wb,h); end
 end
end
end

function x=wrap(x), x=atan2(sin(x),cos(x)); end
function z=ray(p,O,a,range,angles)
ang=p(3)+angles(:); dx=cos(ang); dy=sin(ang);
dx(abs(dx)<1e-12)=1e-12; dy(abs(dy)<1e-12)=1e-12;
X=O(:,1)'-p(1); Y=O(:,2)'-p(2);
x1=(X-a)./dx; x2=(X+a)./dx; y1=(Y-a)./dy; y2=(Y+a)./dy;
lo=max(min(x1,x2),min(y1,y2)); hi=min(max(x1,x2),max(y1,y2)); q=max(lo,0); q(hi<q)=inf;
z=min(range,min(q,[],2))';
end

function ok=isFree(M,P)
x=P(:,1); y=P(:,2);
ok=x>=1 & x<=size(M,2) & y>=1 & y<=size(M,1);
ix=find(ok); ok(ix)=~M(sub2ind(size(M),y(ix),x(ix)));
end

function d=values(D,P)
d=D(sub2ind(size(D),P(:,2),P(:,1)));
end

function D=distanceField(M,g,C)
D=inf(size(M)); D(g(2),g(1))=0;
Q=zeros(numel(M),2); Q(1,:)=g; head=1; tail=1;
while head<=tail
    p=Q(head,:); head=head+1;
    for a=1:4
        q=p+C.A(a,:);
        if isFree(M,q) && isinf(values(D,q))
            D(q(2),q(1))=values(D,p)+1;
            tail=tail+1; Q(tail,:)=q;
        end
    end
end
end

function animationGIF(B,C,file)
% At most 12 frames, a fixed camera and palette; no graphics export engine.
L=B.E{5}.log;
frames=round(linspace(1,height(L),min(12,max(2,height(L)))));
% Fixed 3-3-2 bit palette, zero-based uint8 indices.
q=(0:255)'; cmap=[floor(q/32)/7 mod(floor(q/4),8)/7 mod(q,4)/3];
if isfile(file), delete(file); end
for j=1:numel(frames)
    [V,F,R]=scene(B,C,frames(j));
    I=rasterScene(V,F,R,'',800,600);
    idx=uint8(32*floor(double(I(:,:,1))/32)+4*floor(double(I(:,:,2))/32)+floor(double(I(:,:,3))/64));
    if j==1
        imwrite(idx,cmap,file,'gif','LoopCount',inf,'DelayTime',.25);
    else
        imwrite(idx,cmap,file,'gif','WriteMode','append','DelayTime',.25);
    end
end
assert(numel(imfinfo(file))==numel(frames),'GIF frame count mismatch');
end

function [V,F,R]=scene(B,C,t)
% Actual grid geometry, paths and a graphical robot, not commercial CAD.
u=C.cell; [ny,nx]=size(B.M); V=[]; F=[]; R=[];
[V,F,R]=boxMesh(V,F,R,u*[.5 .5],u*[nx+.5 ny+.5],-.025,0,[.93 .94 .95]);
[y,x]=find(B.M);
for k=1:numel(x)
    h=.65; if x(k)==1 || x(k)==nx || y(k)==1 || y(k)==ny, h=.85; end
    [V,F,R]=boxMesh(V,F,R,u*[x(k)-.5 y(k)-.5],u*[x(k)+.5 y(k)+.5],0,h,[.58 .65 .71]);
end
L=B.E{5}.log; P=u*[L.TrueX L.TrueY];
for j=2:size(P,1)
    a=P(j-1,:); b=P(j,:);
    if norm(a-b)<1e-9, continue; end
    d=b-a; n=.026*[-d(2) d(1)]/norm(d);
    [V,F,R]=prism(V,F,R,[a+n;b+n;b-n;a-n],.012,.025,[.08 .29 .84]);
end
p=P(t,:); th=L.TrueYaw(t);
[V,F,R]=robotMesh(V,F,R,p,th,C.radius);
if L.LidarAvailable(t) && ~L.Collision(t)
    z=L{t,end-71:end};
    for k=1:6:72
        a=th+(k-1)*2*pi/72; q=p+z(k)*[cos(a) sin(a)];
        if norm(q-p)<1e-8 || ~all(isfinite(q)), continue; end
        n=.008*[-sin(a) cos(a)];
        [V,F,R]=prism(V,F,R,[p+n;q+n;q-n;p-n],.34,.345,[.9 .38 .12]);
    end
end
Q=[L{t,{'H1X_m','H2X_m','H3X_m'}}' L{t,{'H1Y_m','H2Y_m','H3Y_m'}}'];
mask=L{t,{'P1','P2','P3'}}>.01;
for j=find(mask(:))'
    if norm(Q(j,:)-p)>1e-6
        [V,F,R]=cylMesh(V,F,R,Q(j,:),.12,.025,.10,[.78 .12 .60]);
    end
end
[V,F,R]=cylMesh(V,F,R,u*B.g,.16,.025,.08,[.08 .63 .28]);
end

function [V,F,R]=robotMesh(V,F,R,p,th,r)
[V,F,R]=cylMesh(V,F,R,p,r,.07,.27,[.05 .32 .85]);
[V,F,R]=cylMesh(V,F,R,p,.085,.27,.39,[.12 .13 .15]);
% Two cylindrical graphical wheels, axis along the local y direction.
for side=[-1 1]
    a=(0:23)'*2*pi/24; x=.065*cos(a); z=.065+.065*sin(a);
    y=side*.15;
    % Prism with its extrusion axis rotated from z to local y.
    [W,G,K]=prism([],[],[],[x z],y-.028,y+.028,[.10 .11 .12]);
    W=W(:,[1 3 2]); W(:,1:2)=W(:,1:2)*[cos(th) sin(th);-sin(th) cos(th)]+p;
    F=[F;G+size(V,1)]; V=[V;W]; R=[R;K];
end
end

function [V,F,R]=boxMesh(V,F,R,a,b,z0,z1,c)
Q=[a; b(1) a(2); b; a(1) b(2)];
[V,F,R]=prism(V,F,R,Q,z0,z1,c);
end

function [V,F,R]=prism(V,F,R,Q,z0,z1,c)
n=size(Q,1); off=size(V,1); V=[V;Q z0*ones(n,1);Q z1*ones(n,1)];
% Triangles, including top and side surfaces.
for j=2:n-1
    F(end+1,:)=off+[n+1 n+j n+j+1]; R(end+1,:)=c;
end
for j=1:n
    k=mod(j,n)+1; shade=.68+.20*mod(j,2);
    F(end+1:end+2,:)=off+[j k n+k;j n+k n+j]; R(end+1:end+2,:)=repmat(c*shade,2,1);
end
end

function [V,F,R]=cylMesh(V,F,R,p,r,z0,z1,c)
a=(0:23)'*2*pi/24; Q=p+r*[cos(a) sin(a)];
[V,F,R]=prism(V,F,R,Q,z0,z1,c);
end

function I=rasterScene(V,F,R,file,W,H,focus,span)
% Software orthographic rasterization with depth buffer. No graphics engine.
if nargin<5, W=1800; end
if nargin<6, H=1400; end
if nargin<7, focus=[]; end
az=38*pi/180; el=60*pi/180;
right=[cos(az) sin(az) 0]; up=[-sin(az)*sin(el) cos(az)*sin(el) cos(el)];
front=cross(right,up); xy=V*[right' up']; dep=V*front';
lo=min(xy); hi=max(xy); scale=min((W-80)/(hi(1)-lo(1)),(H-80)/(hi(2)-lo(2)));
center=(lo+hi)/2;
if ~isempty(focus), center=focus*[right' up']; scale=min(W,H)/span; end
xy=(xy-center)*scale; xy=[xy(:,1)+W/2,H/2-xy(:,2)];
I=uint8(255*ones(H,W,3)); Z=-inf(H,W);
for j=1:size(F,1)
    ix=F(j,:); p=xy(ix,:); d=dep(ix);
    a=max(1,ceil(min(p,[],1))); b=min([W H],floor(max(p,[],1)));
    if any(a>b), continue; end
    den=(p(2,2)-p(3,2))*(p(1,1)-p(3,1))+(p(3,1)-p(2,1))*(p(1,2)-p(3,2));
    if abs(den)<1e-10, continue; end
    for row=a(2):128:b(2)
    last=min(row+127,b(2));
    [X,Y]=meshgrid(a(1):b(1),row:last);
    w1=((p(2,2)-p(3,2))*(X-p(3,1))+(p(3,1)-p(2,1))*(Y-p(3,2)))/den;
    w2=((p(3,2)-p(1,2))*(X-p(3,1))+(p(1,1)-p(3,1))*(Y-p(3,2)))/den;
    w3=1-w1-w2; depth=w1*d(1)+w2*d(2)+w3*d(3);
    old=Z(row:last,a(1):b(1)); mask=w1>=-1e-8 & w2>=-1e-8 & w3>=-1e-8 & depth>old;
    old(mask)=depth(mask); Z(row:last,a(1):b(1))=old;
    for k=1:3
        tile=I(row:last,a(1):b(1),k); tile(mask)=uint8(255*R(j,k)); I(row:last,a(1):b(1),k)=tile;
    end
    end
end
if ~isempty(file)
    imwrite(I,file,'png'); q=imfinfo(file); assert(q.Width==W && q.Height==H,'PNG invalid');
end
end

function chartSVG(B,methods,file)
% Vector graphics produced directly as SVG text, no renderer.
f=fopen(file,'w'); assert(f>0); c=onCleanup(@() fclose(f)); %#ok<NASGU>
svgStart(f,'Localization ambiguity (selected example)');
colors={'#444444','#bc6c25','#6875ae','#008b8b','#1658d6'};
maxT=max(cellfun(@(e) max(e.log.Step),B.E)); maxT=max(1,maxT);
for j=0:4
    x=75+680*j/4; y=390-300*j/4;
    fprintf(f,'<path d="M %.1f 90 V 390 M 75 %.1f H 755" stroke="#dddddd"/>',x,y);
    fprintf(f,'<text x="%.1f" y="412" text-anchor="middle">%.0f</text><text x="65" y="%.1f" text-anchor="end">%.2f</text>',x,maxT*j/4,y+4,log2(3)*j/4);
end
for j=1:5
    L=B.E{j}.log; X=75+680*L.Step/maxT; Y=390-300*L.Entropy_bits/log2(3);
    fprintf(f,'<polyline fill="none" stroke="%s" stroke-width="2.5" points="',colors{j}); fprintf(f,'%.2f,%.2f ',[X Y]'); fprintf(f,'"/>');
    fprintf(f,'<text x="775" y="%d" fill="%s">%s</text>',110+25*j,colors{j},strrep(methods{j},'_',' '));
end
fprintf(f,'<text x="415" y="445" text-anchor="middle">Decision step</text><text transform="translate(20 240) rotate(-90)" text-anchor="middle">Mode entropy (bits)</text></svg>');
end

function benchmarkSVG(S,methods,file)
f=fopen(file,'w'); assert(f>0); c=onCleanup(@() fclose(f)); %#ok<NASGU>
svgStart(f,'Mission success and collision rates');
for j=1:5
    q=strcmp(S.Method,methods{j}) & strcmp(S.Condition,'blackout');
    v=100*S.SuccessRate(q); w=100*S.CollisionRate(q);
    y=90+65*(j-1);
    fprintf(f,'<text x="18" y="%d">%s</text>',y+17,strrep(methods{j},'_',' '));
    fprintf(f,'<rect x="230" y="%d" width="%.1f" height="19" fill="#2563eb"/><text x="%.1f" y="%d">%.1f%%</text>',y,5.5*v,238+5.5*v,y+15,v);
    fprintf(f,'<rect x="230" y="%d" width="%.1f" height="16" fill="#b91c1c"/><text x="%.1f" y="%d">%.1f%%</text>',y+22,5.5*w,238+5.5*w,y+35,w);
end
fprintf(f,'<text x="230" y="445" fill="#2563eb">Success (blackout)</text><text x="470" y="445" fill="#b91c1c">Collision (blackout)</text></svg>');
end

function svgStart(f,titleText)
fprintf(f,'<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="480" viewBox="0 0 1040 480" font-family="Arial,sans-serif" font-size="14"><rect width="1040" height="480" fill="white"/><text x="20" y="35" font-size="21" font-weight="bold">%s</text>',titleText);
end


function recoveryPathsSVG(B,C,file)
% Actual paired trajectories; no replanning or invented points.
f=fopen(file,'w'); assert(f>0); guard=onCleanup(@() fclose(f)); %#ok<NASGU>
[ny,nx]=size(B.M); scale=15; W=2*(nx*scale+40)+30; H=ny*scale+140;
fprintf(f,'<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" font-family="Arial,sans-serif" font-size="13"><rect width="100%%" height="100%%" fill="white"/>',W,H,W,H);
fprintf(f,'<text x="20" y="24" font-size="18" font-weight="bold">Paired recovery trajectories (seed %d)</text>',B.seed);
[y,x]=find(B.M); labels={'Recovery Progress','LARCO'}; colors={'#008b8b','#1658d6'};
for k=1:2
    ox=20+(k-1)*(nx*scale+55); oy=65;
    fprintf(f,'<text x="%g" y="49" font-weight="bold" fill="%s">%s</text>',ox,colors{k},labels{k});
    fprintf(f,'<rect x="%g" y="%g" width="%g" height="%g" fill="#f4f5f6" stroke="#999"/>',ox,oy,nx*scale,ny*scale);
    for j=1:numel(x)
        fprintf(f,'<rect x="%g" y="%g" width="%g" height="%g" fill="#8995a1"/>',ox+(x(j)-1)*scale,oy+(ny-y(j))*scale,scale,scale);
    end
    L=B.E{k+3}.log; X=ox+(L.TrueX-.5)*scale; Y=oy+(ny+.5-L.TrueY)*scale;
    fprintf(f,'<polyline fill="none" stroke="%s" stroke-width="2.7" stroke-linejoin="round" points="',colors{k});
    fprintf(f,'%.2f,%.2f ',[X Y]'); fprintf(f,'"/>');
    rr=find(L.RecoveryAction>0); for j=rr(:)'
        fprintf(f,'<circle cx="%.2f" cy="%.2f" r="3.1" fill="#e78a20"/>',X(j),Y(j));
    end
    gx=ox+(B.g(1)-.5)*scale; gy=oy+(ny+.5-B.g(2))*scale;
    fprintf(f,'<circle cx="%.2f" cy="%.2f" r="5" fill="#27934a"/><circle cx="%.2f" cy="%.2f" r="4" fill="#222"/><circle cx="%.2f" cy="%.2f" r="4" fill="white" stroke="%s" stroke-width="2"/>',gx,gy,X(1),Y(1),X(end),Y(end),colors{k});
    fprintf(f,'<text x="%g" y="%g">Success: %d | decisions: %d | waits: %d</text>',ox,oy+ny*scale+20,B.E{k+3}.success,B.E{k+3}.steps,B.E{k+3}.waits);
end
fprintf(f,'<text x="20" y="%g">Black: start | outlined: final | green: goal | orange: recovery | cell: %.2f m</text></svg>',H-16,C.cell);
end

function robustnessSVG(S,names,file)
% Main benchmark success rates with actual Wilson 95%% intervals.
f=fopen(file,'w'); assert(f>0); guard=onCleanup(@() fclose(f)); %#ok<NASGU>
fprintf(f,'<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="590" viewBox="0 0 1040 590" font-family="Arial,sans-serif" font-size="15"><rect width="1040" height="590" fill="white"/><text x="20" y="30" font-size="21">Mission success with Wilson 95%% intervals</text>');
labels={'Nominal','Reference blackout','Short blackout','Long blackout','LiDAR noise x2','LiDAR noise x3','Encoder errors x2','Encoder errors x3'};
for k=0:5
    x=255+140*k; fprintf(f,'<path d="M %g 60 V 510" stroke="#dddddd"/><text x="%g" y="530" text-anchor="middle">%d</text>',x,x,20*k);
end
for j=1:numel(names)
    y=83+55*(j-1); fprintf(f,'<text x="15" y="%g">%s</text>',y+5,labels{j});
    for k=1:2
        m={'Recovery_Progress','LARCO'}; co={'#008b8b','#1658d6'};
        a=S(strcmp(S.Condition,names{j})&strcmp(S.Method,m{k}),:); assert(height(a)==1);
        yy=y+18*(k-1); x=255+700*a.SuccessRate; lo=255+700*a.SuccessCI_L; hi=255+700*a.SuccessCI_U;
        fprintf(f,'<path d="M %.2f %.2f H %.2f M %.2f %.2f v 10 M %.2f %.2f v 10" stroke="%s" stroke-width="2"/><circle cx="%.2f" cy="%.2f" r="4.5" fill="%s"/>',lo,yy,hi,lo,yy-5,hi,yy-5,co{k},x,yy,co{k});
    end
end
fprintf(f,'<text x="605" y="555" text-anchor="middle">Success rate (%%)</text><text x="20" y="575" fill="#008b8b">Recovery Progress</text><text x="215" y="575" fill="#1658d6">LARCO</text></svg>');
end


function p=integrateDrive(p,w,r,b,h)
v=r*mean(w); om=r*(w(2)-w(1))/b; th=p(3); q=th+om*h;
if abs(om)<1e-9, p(1:2)=p(1:2)+v*h*[cos(th) sin(th)];
else, p(1:2)=p(1:2)+v/om*[sin(q)-sin(th) cos(th)-cos(q)]; end
p(3)=atan2(sin(q),cos(q));
end

function archiveResults(folder,archive,required)
parent=fileparts(archive); if isempty(parent), parent=pwd; end
p=[tempname(parent) '.zip']; c=onCleanup(@() removeFile(p)); %#ok<NASGU>
% Use relative entry names with an explicit parent, also for absolute paths.
[base,leaf,ext]=fileparts(folder); if isempty(base), base=pwd; end
leaf=[leaf ext]; assert(~isempty(leaf),'Pass a directory without trailing slash.');
entries=zip(p,leaf,base);
actual=strrep(string(entries),'\','/');
want=string(leaf)+"/"+strrep(string(required),'\','/');
assert(all(ismember(want,actual)),'ZIP is missing required entries.');
q=dir(p); assert(numel(q)==1 && q.bytes>0,'Empty ZIP.');
[ok,msg]=movefile(p,archive,'f'); assert(ok,msg);
end

function removeFile(p)
if isfile(p), delete(p); end
end
