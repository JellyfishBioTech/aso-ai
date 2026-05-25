from django.contrib import messages
from django.contrib.auth.decorators import login_required, user_passes_test
from django.db.models import Min
from django.shortcuts import get_object_or_404, redirect, render

from .forms import ParticipantRegisterForm, ProblemForm, SubmissionForm
from .models import Problem, Submission


def register(request):
    if request.method == 'POST':
        form = ParticipantRegisterForm(request.POST)
        if form.is_valid():
            form.save()
            messages.success(request, 'Account created. Please log in.')
            return redirect('login')
    else:
        form = ParticipantRegisterForm()
    return render(request, 'challenge/register.html', {'form': form})


@login_required
def problem_list(request):
    return render(request, 'challenge/problem_list.html', {'problems': Problem.objects.all()})


@login_required
@user_passes_test(lambda u: u.is_staff)
def problem_create(request):
    if request.method == 'POST':
        form = ProblemForm(request.POST, request.FILES)
        if form.is_valid():
            form.save()
            return redirect('problem_list')
    else:
        form = ProblemForm()
    return render(request, 'challenge/problem_create.html', {'form': form})


def evaluate_moves(moves: str):
    cleaned = moves.strip().upper()
    valid_symbols = {'U', 'D', 'L', 'R'}
    if not cleaned:
        return False, 0
    if any(ch not in valid_symbols for ch in cleaned):
        return False, 0
    return True, len(cleaned)


@login_required
def submit_solution(request, problem_id):
    problem = get_object_or_404(Problem, id=problem_id)
    if request.method == 'POST':
        form = SubmissionForm(request.POST)
        if form.is_valid():
            submission = form.save(commit=False)
            submission.user = request.user
            submission.problem = problem
            submission.is_valid, submission.score = evaluate_moves(submission.moves)
            submission.save()
            return redirect('status_board')
    else:
        form = SubmissionForm()
    return render(request, 'challenge/submit_solution.html', {'problem': problem, 'form': form})


@login_required
def status_board(request):
    best = (
        Submission.objects.filter(is_valid=True)
        .values('user__username', 'problem__title')
        .annotate(best_score=Min('score'))
        .order_by('problem__title', 'best_score')
    )
    return render(request, 'challenge/status_board.html', {'rows': best})
