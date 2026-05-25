from django.conf import settings
from django.db import models


class Problem(models.Model):
    title = models.CharField(max_length=255)
    image = models.ImageField(upload_to='problems/')
    created_at = models.DateTimeField(auto_now_add=True)

    def __str__(self):
        return self.title


class Submission(models.Model):
    user = models.ForeignKey(settings.AUTH_USER_MODEL, on_delete=models.CASCADE)
    problem = models.ForeignKey(Problem, on_delete=models.CASCADE)
    moves = models.TextField(help_text="Use only U, D, L, R")
    is_valid = models.BooleanField(default=False)
    score = models.IntegerField(default=0)
    created_at = models.DateTimeField(auto_now_add=True)

    class Meta:
        ordering = ['score', 'created_at']

    def __str__(self):
        return f'{self.user} - {self.problem} ({self.score})'
