from django import forms
from django.contrib.auth.forms import UserCreationForm
from django.contrib.auth.models import User

from .models import Problem, Submission


class ParticipantRegisterForm(UserCreationForm):
    class Meta:
        model = User
        fields = ('username', 'password1', 'password2')


class ProblemForm(forms.ModelForm):
    class Meta:
        model = Problem
        fields = ('title', 'image')


class SubmissionForm(forms.ModelForm):
    class Meta:
        model = Submission
        fields = ('moves',)
        widgets = {'moves': forms.Textarea(attrs={'rows': 4})}
